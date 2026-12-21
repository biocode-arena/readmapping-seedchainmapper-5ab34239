#pragma once
#include <algorithm>
#include <cstdint>
#include <vector>

struct Op { int len; char op; }; // M I D
struct AlignOut { std::vector<Op> ops; int score = 0; int startOff = 0; int endOff = 0; };

static const int NEGS = -1000000000;
static const int MATCH_S = 2, MISM_S = -3, GAP_OPEN_S = -10, GAP_EXT_S = -2;

static void mergeOps(std::vector<Op>& ops) {
  std::vector<Op> out;
  for (auto& o : ops) {
    if (o.len <= 0) continue;
    if (!out.empty() && out.back().op == o.op) out.back().len += o.len;
    else out.push_back(o);
  }
  ops.swap(out);
}

// mode 0 global, 1 leading (free ref start, fixed ref end), 2 trailing (fixed ref start, free ref end)
static AlignOut align_dp(const uint8_t* q, int n, const uint8_t* r, int m, int mode) {
  AlignOut res;
  if (n < 0 || m < 0) return res;
  if (n == 0 && m == 0) return res;
  if (n == 0) { // only deletions (should not happen for leading/trailing with n>0)
    res.ops.push_back({m, 'D'}); res.score = GAP_OPEN_S + (m - 1) * GAP_EXT_S; res.endOff = m; return res;
  }
  if (m == 0) { res.ops.push_back({n, 'I'}); res.score = GAP_OPEN_S + (n - 1) * GAP_EXT_S; res.endOff = 0; return res; }
  int W = m + 1;
  auto IDX = [&](int i, int j) { return i * W + j; };
  std::vector<int> M((n + 1) * W, NEGS), Ix((n + 1) * W, NEGS), Iy((n + 1) * W, NEGS);
  std::vector<uint8_t> cM((n + 1) * W, 0), cX((n + 1) * W, 0), cY((n + 1) * W, 0);
  M[IDX(0, 0)] = 0;
  for (int i = 1; i <= n; i++) {
    Ix[IDX(i, 0)] = GAP_OPEN_S + (i - 1) * GAP_EXT_S;
    cX[IDX(i, 0)] = (i == 1) ? 0 : 1;
  }
  for (int j = 1; j <= m; j++) {
    if (mode == 1) { M[IDX(0, j)] = 0; }
    else { Iy[IDX(0, j)] = GAP_OPEN_S + (j - 1) * GAP_EXT_S; cY[IDX(0, j)] = (j == 1) ? 0 : 1; }
  }
  bool full = (std::max(n, m) <= 400);
  int band = 100;
  int drift = m - n;
  for (int i = 1; i <= n; i++) {
    for (int j = 1; j <= m; j++) {
      if (!full && std::abs((j - i) - drift) > band) continue;
      // M
      int best = NEGS; uint8_t bc = 0;
      if (M[IDX(i - 1, j - 1)] > best) { best = M[IDX(i - 1, j - 1)]; bc = 0; }
      if (Ix[IDX(i - 1, j - 1)] > best) { best = Ix[IDX(i - 1, j - 1)]; bc = 1; }
      if (Iy[IDX(i - 1, j - 1)] > best) { best = Iy[IDX(i - 1, j - 1)]; bc = 2; }
      if (best > NEGS / 2) {
        int add = (q[i - 1] < 4 && r[j - 1] < 4) ? (q[i - 1] == r[j - 1] ? MATCH_S : MISM_S) : 0;
        M[IDX(i, j)] = best + add; cM[IDX(i, j)] = bc;
      }
      // Ix (insertion: query base, no ref)
      int bx = NEGS; uint8_t bxc = 0;
      if (M[IDX(i - 1, j)] > NEGS / 2 && M[IDX(i - 1, j)] + GAP_OPEN_S > bx) { bx = M[IDX(i - 1, j)] + GAP_OPEN_S; bxc = 0; }
      if (Ix[IDX(i - 1, j)] > NEGS / 2 && Ix[IDX(i - 1, j)] + GAP_EXT_S > bx) { bx = Ix[IDX(i - 1, j)] + GAP_EXT_S; bxc = 1; }
      if (bx > NEGS / 2) { Ix[IDX(i, j)] = bx; cX[IDX(i, j)] = bxc; }
      // Iy (deletion: ref base, no query)
      int by = NEGS; uint8_t byc = 0;
      if (M[IDX(i, j - 1)] > NEGS / 2 && M[IDX(i, j - 1)] + GAP_OPEN_S > by) { by = M[IDX(i, j - 1)] + GAP_OPEN_S; byc = 0; }
      if (Iy[IDX(i, j - 1)] > NEGS / 2 && Iy[IDX(i, j - 1)] + GAP_EXT_S > by) { by = Iy[IDX(i, j - 1)] + GAP_EXT_S; byc = 1; }
      if (by > NEGS / 2) { Iy[IDX(i, j)] = by; cY[IDX(i, j)] = byc; }
    }
  }
  int fi = n, fj = m, fstate = 0; // 0 M,1 Ix,2 Iy
  if (mode == 2) {
    int best = NEGS;
    for (int j = 0; j <= m; j++) {
      if (M[IDX(n, j)] > best) { best = M[IDX(n, j)]; fj = j; fstate = 0; }
      if (Ix[IDX(n, j)] > best) { best = Ix[IDX(n, j)]; fj = j; fstate = 1; }
      if (Iy[IDX(n, j)] > best) { best = Iy[IDX(n, j)]; fj = j; fstate = 2; }
    }
    res.score = best; res.endOff = fj;
  } else {
    int best = NEGS;
    if (M[IDX(n, m)] > best) { best = M[IDX(n, m)]; fstate = 0; }
    if (Ix[IDX(n, m)] > best) { best = Ix[IDX(n, m)]; fstate = 1; }
    if (Iy[IDX(n, m)] > best) { best = Iy[IDX(n, m)]; fstate = 2; }
    res.score = best; res.endOff = m;
  }
  // traceback
  std::vector<Op> rev;
  int i = fi, j = fj, state = fstate;
  while (true) {
    if (state == 0) {
      if (i == 0) { res.startOff = j; break; }
      if (j == 0) break; // should not happen
      rev.push_back({1, 'M'});
      uint8_t p = cM[IDX(i, j)];
      i--; j--;
      state = (p == 0 ? 0 : (p == 1 ? 1 : 2));
    } else if (state == 1) {
      rev.push_back({1, 'I'});
      uint8_t p = cX[IDX(i, j)];
      i--;
      state = (p == 0 ? 0 : 1);
      if (i == 0 && j == 0) { res.startOff = 0; break; }
      if (i == 0) { res.startOff = j; break; }
    } else {
      rev.push_back({1, 'D'});
      uint8_t p = cY[IDX(i, j)];
      j--;
      state = (p == 0 ? 0 : 2);
      if (i == 0 && j == 0) { res.startOff = 0; break; }
      if (i == 0) { res.startOff = j; break; }
    }
  }
  std::reverse(rev.begin(), rev.end());
  mergeOps(rev);
  res.ops = rev;
  return res;
}
