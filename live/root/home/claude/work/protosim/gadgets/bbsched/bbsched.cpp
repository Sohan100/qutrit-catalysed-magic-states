// Enumerate depth-8 interleaved schedules for the self-dual BB [[42,6,6]] code (H_X = H_Z).
// Tick t: all X checks use term tx[t], all Z checks term tz[t]; terms are (side, i), side L or R, i = 0..3.
// Data conflict rule: X and Z checks use opposite sides in each tick.
// Commutation: for every displacement delta (cell of X check minus cell of Z check), the number of shared
// qubits on which the X check acts before the Z check must be even.
// Output: one line per valid schedule: 8 X terms then 8 Z terms, as codes 0..7 (0-3 = L0..L3, 4-7 = R0..R3).
#include <cstdio>
#include <vector>
#include <algorithm>
#include <array>
#include <cstdlib>
int main(int argc, char** argv) {
  const int l = 7, m = 3;
  int offL[4][2] = {{0,0},{1,2},{5,2},{6,0}};
  int offR[4][2] = {{0,0},{1,0},{2,1},{6,1}};
  // pairs[delta] = list of (termX, termZ) with off(termZ) - off(termX) = delta (same side)
  std::vector<std::pair<int,int>> pairs[21];
  for (int side = 0; side < 2; side++)
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) {
      int (*o)[2] = side ? offR : offL;
      int da = ((o[j][0] - o[i][0]) % l + l) % l, db = ((o[j][1] - o[i][1]) % m + m) % m;
      pairs[da * m + db].push_back({side * 4 + i, side * 4 + j});
    }
  long long count = 0, limit = argc > 1 ? atoll(argv[1]) : -1;
  int perm[4] = {0,1,2,3};
  std::vector<std::array<int,4>> perms;
  do { perms.push_back({perm[0],perm[1],perm[2],perm[3]}); } while (std::next_permutation(perm, perm + 4));
  for (int mask = 0; mask < 256; mask++) {
    if (__builtin_popcount(mask) != 4) continue;
    int A[4], B[4], na = 0, nb = 0;               // A: ticks where X uses L (Z uses R); B: X uses R (Z uses L)
    for (int t = 0; t < 8; t++) { if (mask >> t & 1) A[na++] = t; else B[nb++] = t; }
    for (auto& pxl : perms) for (auto& pxr : perms) {
      int tX[8];
      for (int k = 0; k < 4; k++) { tX[pxl[k]] = A[k]; tX[4 + pxr[k]] = B[k]; }
      for (auto& pzr : perms) for (auto& pzl : perms) {
        int tZ[8];
        for (int k = 0; k < 4; k++) { tZ[4 + pzr[k]] = A[k]; tZ[pzl[k]] = B[k]; }
        bool good = true;
        for (int d = 0; d < 21 && good; d++) {
          int cnt = 0;
          for (auto& pr : pairs[d]) cnt += tX[pr.first] < tZ[pr.second];
          if (cnt & 1) good = false;
        }
        if (good) {
          int termX[8], termZ[8];
          for (int k = 0; k < 8; k++) { termX[tX[k]] = k; termZ[tZ[k]] = k; }
          for (int k = 0; k < 8; k++) printf("%d ", termX[k]);
          for (int k = 0; k < 8; k++) printf("%d%c", termZ[k], k == 7 ? '\n' : ' ');
          count++;
          if (limit > 0 && count >= limit) return 0;
        }
      }
    }
  }
  fprintf(stderr, "total %lld\n", count);
}
