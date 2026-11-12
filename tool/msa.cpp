// msa.cpp - multiple sequence alignment by posterior-probability consistency.
//
// Pipeline: pair-HMM posterior probabilities for every sequence pair ->
// maximum-expected-accuracy similarity -> UPGMA guide tree -> consistency
// transformation of the posteriors -> progressive alignment maximising the
// summed posterior probability -> iterative refinement by random bipartition.
//
// Written from scratch; no external alignment code is used or linked.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

// ---------------------------------------------------------------- constants

static const char *AA = "ARNDCQEGHILKMFPSTWYV";

static const int BL62[20][20] = {
{ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0},
{-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3},
{-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3},
{-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3},
{ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
{-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2},
{-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2},
{ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3},
{-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3},
{-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3},
{-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1},
{-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2},
{-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1},
{-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2},
{ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2},
{ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3},
{-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1},
{ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4}};

static const double BGF[20] = {
0.0787,0.0517,0.0420,0.0530,0.0193,0.0409,0.0656,0.0700,0.0227,0.0591,
0.0960,0.0595,0.0238,0.0398,0.0469,0.0715,0.0559,0.0128,0.0313,0.0653};

// tunables (may be overridden by environment variables, see readParams)
static double P_THRESH  = 0.01;    // sparse posterior cutoff
static int    P_CONSIST = 2;       // consistency iterations
static int    P_REFINE  = 200;     // refinement iterations
static double P_TIME    = 420.0;     // soft wall-time budget in seconds
static double P_WEIGHT  = 0.5;
static double P_GAPO    = 0.00;    // profile-DP gap open
static double P_GAPE    = 0.045;   // profile-DP gap extend     // per-column gap cost in the profile DP     // sequence weighting exponent in consistency

// One pair-HMM parameterisation: two gap-length classes plus a substitution
// score temperature.  Several are averaged to damp parameter sensitivity.
struct HmmPar {
    double d1, e1, d2, e2, temp;
    float em[21][21];
};
static vector<HmmPar> HMMS;

static void buildEmission(HmmPar &h) {
    double Z = 0.0;
    for (int a = 0; a < 20; a++)
        for (int b = 0; b < 20; b++)
            Z += BGF[a] * BGF[b] * pow(2.0, BL62[a][b] / h.temp);
    for (int a = 0; a < 21; a++)
        for (int b = 0; b < 21; b++) h.em[a][b] = 1.0f;
    for (int a = 0; a < 20; a++)
        for (int b = 0; b < 20; b++)
            h.em[a][b] = (float)(pow(2.0, BL62[a][b] / h.temp) / Z);
}

static int aaCode(char c) {
    if (c >= 'a' && c <= 'z') c = (char)(c - 'a' + 'A');
    const char *p = strchr(AA, c);
    if (p && c) return (int)(p - AA);
    switch (c) {
        case 'B': return 2;   // N
        case 'Z': return 6;   // E
        case 'J': return 10;  // L
        case 'U': return 4;   // C
        case 'O': return 11;  // K
        default:  return 20;  // X / unknown
    }
}

// ---------------------------------------------------------------- fasta i/o

struct Seq { string name; string res; vector<uint8_t> code; };

static bool isGapChar(char c) {
    // the scorer's gap set, plus whitespace; every other character is a residue
    return c == '-' || c == '.' || c == '~' || c == '+' || c == '#' ||
           c == ' ' || c == '\t' || c == '\r';
}

static vector<Seq> readFasta(const char *path) {
    FILE *f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "cannot open %s\n", path); exit(1); }
    string all;
    char buf[65536];
    size_t n;
    while ((n = fread(buf, 1, sizeof buf, f)) > 0) all.append(buf, n);
    fclose(f);
    vector<Seq> out;
    size_t i = 0;
    while (i < all.size()) {
        size_t e = all.find('\n', i);
        if (e == string::npos) e = all.size();
        string line = all.substr(i, e - i);
        while (!line.empty() && (line.back() == '\r' || line.back() == '\n'))
            line.pop_back();
        i = e + 1;
        if (line.empty()) continue;
        if (line[0] == '>') {
            out.push_back(Seq());
            out.back().name = line.substr(1);
        } else if (!out.empty()) {
            for (char c : line) if (!isGapChar(c)) out.back().res.push_back(c);
        }
    }
    for (auto &s : out) {
        s.code.resize(s.res.size());
        for (size_t k = 0; k < s.res.size(); k++) s.code[k] = (uint8_t)aaCode(s.res[k]);
    }
    return out;
}

// ------------------------------------------------------------ sparse matrix

struct SparseMat {
    int L1 = 0, L2 = 0;
    vector<int>   rs;    // size L1+2, rows 1..L1
    vector<int>   idx;
    vector<float> val;
    size_t bytes() const { return rs.capacity()*4 + idx.capacity()*4 + val.capacity()*4; }
};

static void transposeMat(const SparseMat &A, SparseMat &T) {
    T.L1 = A.L2; T.L2 = A.L1;
    T.rs.assign(A.L2 + 2, 0);
    int nnz = (int)A.idx.size();
    for (int k = 0; k < nnz; k++) T.rs[A.idx[k] + 1]++;
    for (int j = 1; j <= A.L2 + 1; j++) T.rs[j] += T.rs[j - 1];
    T.idx.resize(nnz); T.val.resize(nnz);
    vector<int> cur(T.rs.begin(), T.rs.end());
    for (int i = 1; i <= A.L1; i++)
        for (int k = A.rs[i]; k < A.rs[i + 1]; k++) {
            int j = A.idx[k];
            int p = cur[j]++;
            T.idx[p] = i; T.val[p] = A.val[k];
        }
}

// ---------------------------------------------------- pair-HMM posteriors

// Fills P with posterior match probabilities >= thr for sequences x,y, using a
// five-state pair HMM: one match state plus two gap-length classes per side
// (a short-indel class and a long-indel class, the latter absorbing terminal
// extensions and large internal insertions).
static void pairPosterior(const vector<uint8_t> &X, const vector<uint8_t> &Y,
                          SparseMat &P, vector<float> &bm,
                          const HmmPar &H, bool accumulate) {
    const int L1 = (int)X.size(), L2 = (int)Y.size();
    P.L1 = L1; P.L2 = L2;
    if (!accumulate) { P.rs.assign(L1 + 2, 0); P.idx.clear(); P.val.clear(); }
    if (L1 == 0 || L2 == 0) { P.rs.assign(L1 + 2, 0); return; }

    const float d1 = (float)H.d1, e1 = (float)H.e1;
    const float d2 = (float)H.d2, e2 = (float)H.e2;
    const float mm = 1.0f - 2.0f * d1 - 2.0f * d2;
    const float g1 = 1.0f - e1, g2 = 1.0f - e2;
    const int W = L2 + 1;

    bm.assign((size_t)(L1 + 1) * W, 0.0f);
    vector<double> cb(L1 + 2, 0.0);
    vector<float> x1c(W), x1n(W), x2c(W), x2n(W), y1c(W), y2c(W);

    // ---------------- backward
    {
        float *B = &bm[(size_t)L1 * W];
        B[L2] = 1.f; x1c[L2] = 1.f; x2c[L2] = 1.f; y1c[L2] = 1.f; y2c[L2] = 1.f;
        for (int j = L2 - 1; j >= 0; j--) {
            float a = y1c[j + 1], b = y2c[j + 1];
            B[j] = d1 * a + d2 * b;
            x1c[j] = 0.f; x2c[j] = 0.f;
            y1c[j] = e1 * a; y2c[j] = e2 * b;
        }
        float mx = 0.f;
        for (int j = 0; j <= L2; j++)
            mx = max(mx, max(B[j], max(y1c[j], y2c[j])));
        if (!(mx > 0.f)) mx = 1.f;
        float inv = 1.f / mx;
        for (int j = 0; j <= L2; j++) {
            B[j] *= inv; x1c[j] *= inv; x2c[j] *= inv;
            y1c[j] *= inv; y2c[j] *= inv;
        }
        cb[L1] = log((double)mx);
    }
    for (int i = L1 - 1; i >= 0; i--) {
        const float *Bn = &bm[(size_t)(i + 1) * W];
        float *B = &bm[(size_t)i * W];
        swap(x1c, x1n); swap(x2c, x2n);
        const float *em = H.em[X[i]];
        {
            float p1 = x1n[L2], p2 = x2n[L2];
            B[L2] = d1 * p1 + d2 * p2;
            x1c[L2] = e1 * p1; x2c[L2] = e2 * p2;
            y1c[L2] = 0.f; y2c[L2] = 0.f;
        }
        for (int j = L2 - 1; j >= 0; j--) {
            float diag = em[Y[j]] * Bn[j + 1];
            float p1 = x1n[j], p2 = x2n[j];
            float q1 = y1c[j + 1], q2 = y2c[j + 1];
            B[j] = mm * diag + d1 * (p1 + q1) + d2 * (p2 + q2);
            x1c[j] = g1 * diag + e1 * p1;
            x2c[j] = g2 * diag + e2 * p2;
            y1c[j] = g1 * diag + e1 * q1;
            y2c[j] = g2 * diag + e2 * q2;
        }
        float mx = 0.f;
        for (int j = 0; j <= L2; j++) {
            float a = max(B[j], max(x1c[j], x2c[j]));
            a = max(a, max(y1c[j], y2c[j]));
            mx = max(mx, a);
        }
        if (!(mx > 0.f)) mx = 1.f;
        float inv = 1.f / mx;
        for (int j = 0; j <= L2; j++) {
            B[j] *= inv; x1c[j] *= inv; x2c[j] *= inv;
            y1c[j] *= inv; y2c[j] *= inv;
        }
        cb[i] = cb[i + 1] + log((double)mx);
    }

    double logZ = log((double)max(bm[0], 1e-30f)) + cb[0];

    // ---------------- forward, streaming out posteriors
    vector<float> fmP(W, 0.f), fmC(W, 0.f);
    vector<float> a1P(W, 0.f), a1C(W, 0.f), a2P(W, 0.f), a2C(W, 0.f);
    vector<float> b1P(W, 0.f), b1C(W, 0.f), b2P(W, 0.f), b2C(W, 0.f);
    vector<double> cf(L1 + 1, 0.0);
    {
        fmP[0] = 1.f;
        for (int j = 1; j <= L2; j++) {
            b1P[j] = d1 * fmP[j - 1] + e1 * b1P[j - 1];
            b2P[j] = d2 * fmP[j - 1] + e2 * b2P[j - 1];
        }
        float mx = 0.f;
        for (int j = 0; j <= L2; j++)
            mx = max(mx, max(fmP[j], max(b1P[j], b2P[j])));
        if (!(mx > 0.f)) mx = 1.f;
        float inv = 1.f / mx;
        for (int j = 0; j <= L2; j++) { fmP[j] *= inv; b1P[j] *= inv; b2P[j] *= inv; }
        cf[0] = log((double)mx);
    }

    vector<int> ridx; vector<float> rval;
    vector<int> newRs(L1 + 2, 0);
    vector<int> outIdx; vector<float> outVal;
    if (accumulate) { outIdx.reserve(P.idx.size()); outVal.reserve(P.val.size()); }

    for (int i = 1; i <= L1; i++) {
        const float *em = H.em[X[i - 1]];
        fmC[0] = 0.f;
        a1C[0] = d1 * fmP[0] + e1 * a1P[0];
        a2C[0] = d2 * fmP[0] + e2 * a2P[0];
        b1C[0] = 0.f; b2C[0] = 0.f;
        for (int j = 1; j <= L2; j++) {
            float m = em[Y[j - 1]] * (mm * fmP[j - 1] +
                                      g1 * (a1P[j - 1] + b1P[j - 1]) +
                                      g2 * (a2P[j - 1] + b2P[j - 1]));
            fmC[j] = m;
            a1C[j] = d1 * fmP[j] + e1 * a1P[j];
            a2C[j] = d2 * fmP[j] + e2 * a2P[j];
            b1C[j] = d1 * fmC[j - 1] + e1 * b1C[j - 1];
            b2C[j] = d2 * fmC[j - 1] + e2 * b2C[j - 1];
        }
        float mx = 0.f;
        for (int j = 0; j <= L2; j++) {
            float a = max(fmC[j], max(a1C[j], a2C[j]));
            a = max(a, max(b1C[j], b2C[j]));
            mx = max(mx, a);
        }
        if (!(mx > 0.f)) mx = 1.f;
        float inv = 1.f / mx;
        for (int j = 0; j <= L2; j++) {
            fmC[j] *= inv; a1C[j] *= inv; a2C[j] *= inv;
            b1C[j] *= inv; b2C[j] *= inv;
        }
        cf[i] = cf[i - 1] + log((double)mx);

        double sc = exp(cf[i] + cb[i] - logZ);
        const float *B = &bm[(size_t)i * W];
        ridx.clear(); rval.clear();
        for (int j = 1; j <= L2; j++) {
            double p = (double)fmC[j] * (double)B[j] * sc;
            if (p >= 1e-4) {
                if (p > 1.0) p = 1.0;
                ridx.push_back(j); rval.push_back((float)p);
            }
        }
        if (accumulate) {
            // merge row i of the accumulator with the new row
            newRs[i] = (int)outIdx.size();
            int a = P.rs[i], b = P.rs[i + 1];
            size_t u = 0;
            while (a < b || u < ridx.size()) {
                if (u == ridx.size() || (a < b && P.idx[a] < ridx[u])) {
                    outIdx.push_back(P.idx[a]); outVal.push_back(P.val[a]); a++;
                } else if (a == b || ridx[u] < P.idx[a]) {
                    outIdx.push_back(ridx[u]); outVal.push_back(rval[u]); u++;
                } else {
                    outIdx.push_back(P.idx[a]);
                    outVal.push_back(P.val[a] + rval[u]); a++; u++;
                }
            }
        } else {
            newRs[i] = (int)outIdx.size();
            outIdx.insert(outIdx.end(), ridx.begin(), ridx.end());
            outVal.insert(outVal.end(), rval.begin(), rval.end());
        }
        swap(fmP, fmC); swap(a1P, a1C); swap(a2P, a2C);
        swap(b1P, b1C); swap(b2P, b2C);
    }
    newRs[0] = 0; newRs[L1 + 1] = (int)outIdx.size();
    P.rs.swap(newRs); P.idx.swap(outIdx); P.val.swap(outVal);
}

// Average the posteriors of several HMM parameterisations, then prune.
static void pairPosteriorEnsemble(const vector<uint8_t> &X, const vector<uint8_t> &Y,
                                  SparseMat &P, vector<float> &bm, float thr) {
    int n = (int)HMMS.size();
    P.rs.clear(); P.idx.clear(); P.val.clear();
    for (int h = 0; h < n; h++)
        pairPosterior(X, Y, P, bm, HMMS[h], h > 0);
    if (P.idx.empty()) return;
    float inv = 1.0f / (float)n;
    int L1 = P.L1;
    vector<int> rs(L1 + 2, 0); vector<int> idx; vector<float> val;
    idx.reserve(P.idx.size()); val.reserve(P.val.size());
    for (int i = 1; i <= L1; i++) {
        rs[i] = (int)idx.size();
        for (int t = P.rs[i]; t < P.rs[i + 1]; t++) {
            float v = P.val[t] * inv;
            if (v >= thr) { idx.push_back(P.idx[t]); val.push_back(v > 1.f ? 1.f : v); }
        }
    }
    rs[L1 + 1] = (int)idx.size();
    P.rs.swap(rs); P.idx.swap(idx); P.val.swap(val);
    P.idx.shrink_to_fit(); P.val.shrink_to_fit();
}

// maximum expected accuracy score (sum of posteriors along best path)
static double meaScore(const SparseMat &P, vector<float> &prev, vector<float> &cur,
                       vector<float> &dtmp) {
    int L1 = P.L1, L2 = P.L2;
    if (L1 == 0 || L2 == 0) return 0.0;
    prev.assign(L2 + 1, 0.f);
    cur.assign(L2 + 1, 0.f);
    dtmp.assign(L2 + 1, -1.f);
    for (int i = 1; i <= L1; i++) {
        int a = P.rs[i], b = P.rs[i + 1];
        for (int k = a; k < b; k++) dtmp[P.idx[k]] = prev[P.idx[k] - 1] + P.val[k];
        cur[0] = 0.f;
        for (int j = 1; j <= L2; j++) {
            float v = prev[j] > cur[j - 1] ? prev[j] : cur[j - 1];
            if (dtmp[j] > v) v = dtmp[j];
            cur[j] = v;
        }
        for (int k = a; k < b; k++) dtmp[P.idx[k]] = -1.f;
        swap(prev, cur);
    }
    return prev[L2];
}

// ------------------------------------------------------------- guide tree

struct Node { int left = -1, right = -1; };

static void upgma(int N, const vector<double> &sim, vector<Node> &nodes, int &root,
                  vector<double> &height) {
    nodes.assign(2 * N, Node());
    height.assign(2 * N, 0.0);
    vector<int> active;
    vector<int> size(2 * N, 1);
    vector<vector<double>> d(2 * N, vector<double>());
    // similarity matrix, cluster-averaged
    vector<double> S((size_t)(2 * N) * (2 * N), 0.0);
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) S[(size_t)i * 2 * N + j] = sim[(size_t)i * N + j];
    for (int i = 0; i < N; i++) active.push_back(i);
    int next = N;
    while (active.size() > 1) {
        double best = -1e18; int bi = 0, bj = 1;
        for (size_t a = 0; a < active.size(); a++)
            for (size_t b = a + 1; b < active.size(); b++) {
                double v = S[(size_t)active[a] * 2 * N + active[b]];
                if (v > best) { best = v; bi = (int)a; bj = (int)b; }
            }
        int ci = active[bi], cj = active[bj];
        int nn = next++;
        nodes[nn].left = ci; nodes[nn].right = cj;
        height[nn] = max(max((1.0 - best) * 0.5, height[ci]), height[cj]);
        size[nn] = size[ci] + size[cj];
        for (size_t a = 0; a < active.size(); a++) {
            int c = active[a];
            if (c == ci || c == cj) continue;
            double v = (S[(size_t)ci * 2 * N + c] * size[ci] +
                        S[(size_t)cj * 2 * N + c] * size[cj]) / (double)(size[ci] + size[cj]);
            S[(size_t)nn * 2 * N + c] = v;
            S[(size_t)c * 2 * N + nn] = v;
        }
        vector<int> na;
        for (size_t a = 0; a < active.size(); a++)
            if (active[a] != ci && active[a] != cj) na.push_back(active[a]);
        na.push_back(nn);
        active.swap(na);
    }
    root = active[0];
    (void)d;
}

// --------------------------------------------------------- alignment types

struct Aln {
    vector<int> ids;                // sequence indices
    vector<vector<int>> pos;        // pos[k][c] = 1-based residue index or 0
    int ncols = 0;
};

static int G_N = 0;
static vector<SparseMat> *G_post = nullptr;

// Build score matrix and run Needleman-Wunsch without gap penalties.
static void alignProfiles(const Aln &A, const Aln &B, Aln &out) {
    const int nA = A.ncols, nB = B.ncols;
    const int N = G_N;
    vector<SparseMat> &post = *G_post;

    vector<float> S((size_t)nA * nB, 0.f);
    // residue -> column maps for B
    vector<vector<int>> colB(B.ids.size());
    for (size_t l = 0; l < B.ids.size(); l++) {
        int maxr = 0;
        for (int c = 0; c < nB; c++) maxr = max(maxr, B.pos[l][c]);
        colB[l].assign(maxr + 1, -1);
        for (int c = 0; c < nB; c++) { int r = B.pos[l][c]; if (r) colB[l][r] = c; }
    }
    for (size_t k = 0; k < A.ids.size(); k++) {
        int x = A.ids[k];
        for (size_t l = 0; l < B.ids.size(); l++) {
            int y = B.ids[l];
            const SparseMat &P = post[(size_t)x * N + y];
            if (P.idx.empty()) continue;
            const vector<int> &cb = colB[l];
            for (int c = 0; c < nA; c++) {
                int i = A.pos[k][c];
                if (!i) continue;
                float *row = &S[(size_t)c * nB];
                for (int t = P.rs[i]; t < P.rs[i + 1]; t++) {
                    int j = P.idx[t];
                    if (j < (int)cb.size()) { int cc = cb[j]; if (cc >= 0) row[cc] += P.val[t]; }
                }
            }
        }
    }
    // DP with an affine gap cost on top of the posterior score.  The
    // posteriors already carry a gap model, so the open cost is small and the
    // extend cost is near zero: it only stops the alignment from fragmenting
    // into many one-residue columns where the posterior score is flat, and
    // leaves large insertions and terminal extensions essentially free.
    const double np = (double)A.ids.size() * (double)B.ids.size();
    const float go = (float)(P_GAPO * np);
    const float ge = (float)(P_GAPE * np);
    const int W = nB + 1;
    const float NEG = -1e30f;
    vector<uint8_t> tb((size_t)(nA + 1) * W, 0);   // 2 bits of predecessor per state
    vector<float> mP(W), mC(W), xP(W), xC(W), yP(W), yC(W);
    {
        mP[0] = 0.f; xP[0] = NEG; yP[0] = NEG;
        for (int j = 1; j <= nB; j++) {
            mP[j] = NEG; xP[j] = NEG;
            yP[j] = -(go + ge * j);
            tb[j] = (uint8_t)((j == 1 ? 0 : 2) << 4);
        }
    }
    for (int i = 1; i <= nA; i++) {
        const float *srow = &S[(size_t)(i - 1) * nB];
        uint8_t *trow = &tb[(size_t)i * W];
        mC[0] = NEG; yC[0] = NEG;
        xC[0] = -(go + ge * i);
        trow[0] = (uint8_t)((i == 1 ? 0 : 1) << 2);
        for (int j = 1; j <= nB; j++) {
            float best = mP[j - 1]; uint8_t st = 0;
            if (xP[j - 1] > best) { best = xP[j - 1]; st = 1; }
            if (yP[j - 1] > best) { best = yP[j - 1]; st = 2; }
            mC[j] = best + srow[j - 1];
            uint8_t code = st;

            float o = mP[j] - go - ge, e = xP[j] - ge;
            if (o >= e) { xC[j] = o; }
            else        { xC[j] = e; code |= (uint8_t)(1 << 2); }

            o = mC[j - 1] - go - ge; e = yC[j - 1] - ge;
            if (o >= e) { yC[j] = o; }
            else        { yC[j] = e; code |= (uint8_t)(2 << 4); }
            trow[j] = code;
        }
        swap(mP, mC); swap(xP, xC); swap(yP, yC);
    }
    // traceback
    vector<pair<int,int>> path;   // (colA or -1, colB or -1)
    int i = nA, j = nB;
    int st = 0;
    { float b = mP[nB]; if (xP[nB] > b) { b = xP[nB]; st = 1; }
      if (yP[nB] > b) { b = yP[nB]; st = 2; } }
    while (i > 0 || j > 0) {
        if (i == 0) st = 2;
        else if (j == 0) st = 1;
        uint8_t code = tb[(size_t)i * W + j];
        int prev = (code >> (2 * st)) & 3;
        if (st == 0)      { path.push_back({i - 1, j - 1}); i--; j--; }
        else if (st == 1) { path.push_back({i - 1, -1});    i--; }
        else              { path.push_back({-1, j - 1});    j--; }
        st = prev;
    }
    reverse(path.begin(), path.end());

    out.ids.clear();
    out.ids.insert(out.ids.end(), A.ids.begin(), A.ids.end());
    out.ids.insert(out.ids.end(), B.ids.begin(), B.ids.end());
    out.ncols = (int)path.size();
    out.pos.assign(out.ids.size(), vector<int>(out.ncols, 0));
    for (int c = 0; c < out.ncols; c++) {
        int ca = path[c].first, cbb = path[c].second;
        if (ca >= 0) for (size_t k = 0; k < A.ids.size(); k++) out.pos[k][c] = A.pos[k][ca];
        if (cbb >= 0) for (size_t l = 0; l < B.ids.size(); l++)
            out.pos[A.ids.size() + l][c] = B.pos[l][cbb];
    }
}

// ------------------------------------------------------------------- main

static uint64_t rngState = 88172645463325252ULL;
static inline uint64_t xrand() {
    rngState ^= rngState << 13; rngState ^= rngState >> 7; rngState ^= rngState << 17;
    return rngState;
}

static double envd(const char *k, double v) {
    const char *e = getenv(k); return e ? atof(e) : v;
}
static int envi(const char *k, int v) {
    const char *e = getenv(k); return e ? atoi(e) : v;
}

static void readParams() {
    P_THRESH  = envd("MSA_THRESH", P_THRESH);
    P_CONSIST = envi("MSA_CONSIST", P_CONSIST);
    P_REFINE  = envi("MSA_REFINE", P_REFINE);
    P_TIME    = envd("MSA_TIME", P_TIME);
    P_WEIGHT  = envd("MSA_WEIGHT", P_WEIGHT);
    P_GAPO    = envd("MSA_GAPO", P_GAPO);
    P_GAPE    = envd("MSA_GAPE", P_GAPE);

    // Explicit ensemble of pair-HMM parameterisations.  Members differ in the
    // substitution temperature, the short-indel class and - most importantly -
    // the long-indel class, whose extension probability controls how cheaply
    // terminal extensions and large internal insertions can be skipped.
    static double SET[4][5] = {
        // temp    d1      e1     d2      e2
        {  2.50, 0.0350, 0.550, 0.0080, 0.930 },
        {  2.05, 0.0200, 0.420, 0.0040, 0.990 },
        {  3.10, 0.0550, 0.680, 0.0140, 0.880 },
        {  2.70, 0.0120, 0.300, 0.0025, 0.960 }};
    int nh = envi("MSA_NHMM", 1);
    char key[16];
    HMMS.clear();
    for (int h = 0; h < nh && h < 4; h++) {
        HmmPar H;
        snprintf(key, sizeof key, "MSA_T%d", h); H.temp = envd(key, SET[h][0]);
        snprintf(key, sizeof key, "MSA_A%d", h); H.d1   = envd(key, SET[h][1]);
        snprintf(key, sizeof key, "MSA_B%d", h); H.e1   = envd(key, SET[h][2]);
        snprintf(key, sizeof key, "MSA_C%d", h); H.d2   = envd(key, SET[h][3]);
        snprintf(key, sizeof key, "MSA_D%d", h); H.e2   = envd(key, SET[h][4]);
        buildEmission(H);
        HMMS.push_back(H);
    }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: msa in.fasta out.afa [threads]\n"); return 1; }
    auto t0 = chrono::steady_clock::now();
    auto elapsed = [&]() {
        return chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    };
    int threads = argc > 3 ? atoi(argv[3]) : 1;
    if (threads < 1) threads = 1;
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    readParams();

    vector<Seq> seqs = readFasta(argv[1]);
    int N = (int)seqs.size();
    if (N == 0) { fprintf(stderr, "no sequences\n"); return 1; }
    G_N = N;

    FILE *fo = nullptr;
    auto writeOut = [&](const Aln &aln) {
        // build gapped rows
        vector<string> rows(N);
        vector<int> where(N, -1);
        for (size_t k = 0; k < aln.ids.size(); k++) where[aln.ids[k]] = (int)k;
        fo = fopen(argv[2], "wb");
        if (!fo) { fprintf(stderr, "cannot write %s\n", argv[2]); exit(1); }
        string line;
        for (int s = 0; s < N; s++) {
            int k = where[s];
            line.assign(aln.ncols, '-');
            if (k >= 0)
                for (int c = 0; c < aln.ncols; c++) {
                    int r = aln.pos[k][c];
                    if (r) line[c] = seqs[s].res[r - 1];
                }
            fputc('>', fo);
            fwrite(seqs[s].name.data(), 1, seqs[s].name.size(), fo);
            fputc('\n', fo);
            for (size_t p = 0; p < line.size(); p += 60) {
                size_t l = min((size_t)60, line.size() - p);
                fwrite(line.data() + p, 1, l, fo);
                fputc('\n', fo);
            }
            if (line.empty()) fputc('\n', fo);
        }
        fclose(fo);
    };

    if (N == 1) {
        Aln a; a.ids.push_back(0);
        a.ncols = (int)seqs[0].res.size();
        a.pos.assign(1, vector<int>(a.ncols));
        for (int c = 0; c < a.ncols; c++) a.pos[0][c] = c + 1;
        writeOut(a);
        return 0;
    }

    // ---- scale work to the family size
    double totRes = 0; size_t maxL = 0;
    for (auto &s : seqs) { totRes += s.res.size(); maxL = max(maxL, s.res.size()); }
    double avgL = totRes / N;
    double thr = P_THRESH;
    // estimated sparse memory: pairs * 2 * avgL * nnzPerRow * 8 bytes
    double est = (double)N * (N - 1) * avgL * 3.0 * 8.0;
    // measured: peak RSS is roughly 4 x est bytes at threshold 0.01
    if (est > 7.0e8) thr = max(thr, 0.015);
    if (est > 1.5e9) thr = max(thr, 0.03);
    if (est > 3.0e9) thr = max(thr, 0.06);

    vector<SparseMat> post((size_t)N * N);
    G_post = &post;
    vector<double> sim((size_t)N * N, 0.0);

    vector<pair<int,int>> pairs;
    for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) pairs.push_back({i, j});

#pragma omp parallel
    {
        vector<float> bm, pv, cv, dt;
#pragma omp for schedule(dynamic, 1)
        for (int p = 0; p < (int)pairs.size(); p++) {
            int x = pairs[p].first, y = pairs[p].second;
            SparseMat &M = post[(size_t)x * N + y];
            pairPosteriorEnsemble(seqs[x].code, seqs[y].code, M, bm, (float)thr);
            double s = meaScore(M, pv, cv, dt);
            double den = (double)min(seqs[x].res.size(), seqs[y].res.size());
            double v = den > 0 ? s / den : 0.0;
            sim[(size_t)x * N + y] = v; sim[(size_t)y * N + x] = v;
            transposeMat(M, post[(size_t)y * N + x]);
        }
    }
    for (int i = 0; i < N; i++) sim[(size_t)i * N + i] = 1.0;

    // ---- guide tree
    vector<Node> nodes; int root; vector<double> height;
    upgma(N, sim, nodes, root, height);

    // ---- ClustalW-style tree weights: each leaf accumulates branch length
    // divided by the number of leaves sharing that branch.  Redundant
    // subfamilies are down-weighted, orphan sequences up-weighted.
    vector<double> wt(N, 1.0);
    if (P_WEIGHT > 0.0) {
        vector<int> nleaf(2 * N, 1);
        vector<int> post;
        {
            vector<int> st{root};
            while (!st.empty()) {
                int n = st.back(); st.pop_back();
                post.push_back(n);
                if (n >= N) { st.push_back(nodes[n].left); st.push_back(nodes[n].right); }
            }
            for (int t = (int)post.size() - 1; t >= 0; t--) {
                int n = post[t];
                if (n >= N) nleaf[n] = nleaf[nodes[n].left] + nleaf[nodes[n].right];
            }
        }
        vector<double> acc(2 * N, 0.0);
        for (size_t t = 0; t < post.size(); t++) {   // pre-order
            int n = post[t];
            if (n < N) continue;
            for (int c : {nodes[n].left, nodes[n].right}) {
                double bl = max(0.0, height[n] - height[c]);
                acc[c] = acc[n] + bl / (double)nleaf[c];
            }
        }
        double sum = 0.0;
        for (int i = 0; i < N; i++) { wt[i] = max(1e-6, acc[i]); sum += wt[i]; }
        if (sum <= 0) { for (int i = 0; i < N; i++) wt[i] = 1.0; }
        else {
            double m = sum / N;
            for (int i = 0; i < N; i++) {
                wt[i] = pow(wt[i] / m, P_WEIGHT);
                wt[i] = min(4.0, max(0.15, wt[i]));
            }
        }
    }

    // ---- consistency transformation
    int nCons = P_CONSIST;
    {
        // keep the cost sane on big families
        double cost = (double)N * N * N * avgL * 9.0;
        if (cost > 4e11) nCons = min(nCons, 1);
        if (cost > 2e12) nCons = 0;
    }
    for (int it = 0; it < nCons; it++) {
        if (P_TIME > 0 && elapsed() > P_TIME * 0.45) break;
        vector<SparseMat> np((size_t)N * N);
#pragma omp parallel
        {
            vector<float> dense;
            vector<int> touched;
#pragma omp for schedule(dynamic, 1)
            for (int p = 0; p < (int)pairs.size(); p++) {
                int x = pairs[p].first, y = pairs[p].second;
                const SparseMat &P0 = post[(size_t)x * N + y];
                int L1 = P0.L1, L2 = P0.L2;
                if (L1 == 0 || L2 == 0) { np[(size_t)x * N + y] = P0; continue; }
                dense.assign((size_t)L1 * L2, 0.f);
                // z = x and z = y contribute P(x,y) twice
                float wsum = (float)(wt[x] + wt[y]);
                float wself = (float)(wt[x] + wt[y]);
                for (int i = 1; i <= L1; i++) {
                    float *row = &dense[(size_t)(i - 1) * L2];
                    for (int t = P0.rs[i]; t < P0.rs[i + 1]; t++)
                        row[P0.idx[t] - 1] += wself * P0.val[t];
                }
                for (int z = 0; z < N; z++) {
                    if (z == x || z == y) continue;
                    const SparseMat &A = post[(size_t)x * N + z];
                    const SparseMat &B = post[(size_t)z * N + y];
                    wsum += (float)wt[z];
                    if (A.idx.empty() || B.idx.empty()) continue;
                    float wz = (float)wt[z];
                    for (int i = 1; i <= L1; i++) {
                        int a0 = A.rs[i], a1 = A.rs[i + 1];
                        if (a0 == a1) continue;
                        float *row = &dense[(size_t)(i - 1) * L2];
                        for (int t = a0; t < a1; t++) {
                            int k = A.idx[t];
                            float av = A.val[t] * wz;
                            for (int u = B.rs[k]; u < B.rs[k + 1]; u++)
                                row[B.idx[u] - 1] += av * B.val[u];
                        }
                    }
                }
                SparseMat &Q = np[(size_t)x * N + y];
                Q.L1 = L1; Q.L2 = L2;
                Q.rs.assign(L1 + 2, 0);
                float inv = wsum > 0.f ? 1.0f / wsum : 1.0f;
                float th = (float)thr;
                for (int i = 1; i <= L1; i++) {
                    Q.rs[i] = (int)Q.idx.size();
                    float *row = &dense[(size_t)(i - 1) * L2];
                    for (int j = 0; j < L2; j++) {
                        float v = row[j] * inv;
                        if (v >= th) { Q.idx.push_back(j + 1); Q.val.push_back(v > 1.f ? 1.f : v); }
                    }
                }
                Q.rs[L1 + 1] = (int)Q.idx.size();
                Q.idx.shrink_to_fit(); Q.val.shrink_to_fit();
                transposeMat(Q, np[(size_t)y * N + x]);
            }
        }
        post.swap(np);
    }

    // ---- progressive alignment
    vector<Aln> alns(2 * N);
    for (int i = 0; i < N; i++) {
        alns[i].ids.push_back(i);
        alns[i].ncols = (int)seqs[i].res.size();
        alns[i].pos.assign(1, vector<int>(alns[i].ncols));
        for (int c = 0; c < alns[i].ncols; c++) alns[i].pos[0][c] = c + 1;
    }
    // post-order
    {
        vector<int> stack1, order;
        stack1.push_back(root);
        while (!stack1.empty()) {
            int n = stack1.back(); stack1.pop_back();
            if (n < N) continue;
            order.push_back(n);
            stack1.push_back(nodes[n].left);
            stack1.push_back(nodes[n].right);
        }
        for (int t = (int)order.size() - 1; t >= 0; t--) {
            int n = order[t];
            alignProfiles(alns[nodes[n].left], alns[nodes[n].right], alns[n]);
            alns[nodes[n].left] = Aln();
            alns[nodes[n].right] = Aln();
        }
    }
    Aln cur = alns[root];

    // ---- iterative refinement
    // Each round removes one group of sequences from the alignment and
    // realigns the two projected profiles under the same posterior objective,
    // so the objective can never decrease.  Groups come from the guide tree
    // first (subtree vs rest), then leave-one-out, then random bipartitions.
    {
        vector<char> mem(N, 0);
        auto doSplit = [&](const vector<char> &m) {
            int n1 = 0;
            for (size_t k = 0; k < cur.ids.size(); k++) n1 += m[cur.ids[k]] ? 1 : 0;
            if (n1 == 0 || n1 == (int)cur.ids.size()) return;
            Aln A, B;
            for (size_t k = 0; k < cur.ids.size(); k++) {
                Aln &D = m[cur.ids[k]] ? B : A;
                D.ids.push_back(cur.ids[k]);
                D.pos.push_back(cur.pos[k]);
            }
            int nc = cur.ncols;
            auto compress = [&](Aln &D) {
                vector<int> keep;
                for (int c = 0; c < nc; c++) {
                    bool any = false;
                    for (size_t k = 0; k < D.ids.size(); k++)
                        if (D.pos[k][c]) { any = true; break; }
                    if (any) keep.push_back(c);
                }
                for (size_t k = 0; k < D.ids.size(); k++) {
                    vector<int> nv(keep.size());
                    for (size_t c = 0; c < keep.size(); c++) nv[c] = D.pos[k][keep[c]];
                    D.pos[k].swap(nv);
                }
                D.ncols = (int)keep.size();
            };
            compress(A); compress(B);
            Aln merged;
            alignProfiles(A, B, merged);
            cur = merged;
        };
        auto budgetLeft = [&]() { return P_TIME <= 0 || elapsed() < P_TIME * 0.9; };

        // leaf sets of every internal node
        vector<vector<char>> treeSplits;
        {
            vector<vector<int>> leaves(2 * N);
            vector<int> post;
            vector<int> st{root};
            while (!st.empty()) {
                int n = st.back(); st.pop_back();
                post.push_back(n);
                if (n >= N) { st.push_back(nodes[n].left); st.push_back(nodes[n].right); }
            }
            for (int t = (int)post.size() - 1; t >= 0; t--) {
                int n = post[t];
                if (n < N) leaves[n].push_back(n);
                else {
                    leaves[n] = leaves[nodes[n].left];
                    leaves[n].insert(leaves[n].end(), leaves[nodes[n].right].begin(),
                                     leaves[nodes[n].right].end());
                }
            }
            for (int n = N; n < 2 * N; n++) {
                if (n == root || leaves[n].empty()) continue;
                if ((int)leaves[n].size() == N) continue;
                vector<char> m(N, 0);
                for (int l : leaves[n]) m[l] = 1;
                treeSplits.push_back(m);
            }
        }

        int passes = envi("MSA_TREEREF", 2);
        for (int r = 0; r < passes; r++)
            for (auto &m : treeSplits) {
                if (!budgetLeft()) break;
                doSplit(m);
            }
        if (envi("MSA_LOO", 0) && N <= 60)
            for (int i = 0; i < N; i++) {
                if (!budgetLeft()) break;
                fill(mem.begin(), mem.end(), 0);
                mem[i] = 1;
                doSplit(mem);
            }
        // Random bipartitions only pay off once the tree pass cannot cover the
        // split space; for small families they only churn ties.
        int nrand = N >= envi("MSA_RANDMIN", 16) ? P_REFINE : 0;
        for (int it = 0; it < nrand; it++) {
            if (!budgetLeft()) break;
            for (int i = 0; i < N; i++) mem[i] = (char)(xrand() & 1);
            doSplit(mem);
        }
    }

    writeOut(cur);
    return 0;
}
