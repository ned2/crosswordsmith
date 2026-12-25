/* search_c.h (C2) - M2's algorithm in C: same packing, same order of work. */
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#define MAXW 128
#define MAXL 64
#define MAXC 8192
typedef struct { int id, len; int l[MAXL]; } wrd;
typedef struct { long top, bottom, left, right; } wn;
typedef struct ban { long at; struct ban *next; } ban;
typedef struct { int n, d[MAXL*MAXL]; } xl;
typedef struct { long a, b; } debt;

static wrd wd[MAXW + 1];
static xl *xs[MAXW + 1][MAXW + 1];
static int K, counting, plain, out_id[MAXW], shuffle, np;
static long N_, W, maxn, nodes, layouts, placements, out_at[MAXW], out_reward;
static uint64_t rng, digest;
static int cellv[MAXC], cnt[MAXW + 1], pid[MAXW];
static long pat[MAXW];
static ban *bans[MAXW + 1];
static const wn *cur_win;

#ifdef C2_DIGEST
#define HASH(v) (digest = (digest ^ (uint64_t)(int64_t)(v)) * 0x100000001B3ull)
#else
#define HASH(v) ((void)0)
#endif

static uint64_t c2_draw(void)
{ uint64_t z = (rng += 0x9E3779B97F4A7C15ull);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; return z ^ (z >> 31); }
static void permute(int *a, int n)
{ int b[MAXW]; memcpy(b, a, n * sizeof *a);
  for (int m = n, i = 0; m; m--, i++) { int r = c2_draw() % (uint64_t)m; a[i] = b[r]; memmove(b + r, b + r + 1, (m - r - 1) * sizeof *b); } }

static xl *crossings_c(int t, int p)
{ xl *x = xs[t][p];
  if (x) return x;
  const wrd *a = &wd[t], *b = &wd[p]; int tmp[MAXL*MAXL], n = 0;
  for (int v = 0; v < a->len; v++) {
    int seen = 0; for (int k = 0; k < v; k++) seen |= a->l[k] == a->l[v];
    if (seen) continue;
    for (int pp = 0; pp < b->len; pp++) if (b->l[pp] == a->l[v])
      for (int i = v; i < a->len; i++) if (a->l[i] == a->l[v]) tmp[n++] = pp << 16 | i; }
  x = malloc(sizeof(int) * (n + 1)); x->n = n; memcpy(x->d, tmp, n * sizeof(int));
  return xs[t][p] = x; }
static inline int crossing_at_c(long pa, int x, int len, const wn *w, long *at)
{ long pp = x >> 16, i = x & 0xffff, s = pa >> 1;
  if (!(pa & 1)) { s += pp - W*i; if (s < w->top || s + W*(len - 1) > w->bottom) return 0; *at = s*2 + 1; }
  else { s += W*pp - i; long c = (s - 1) % W; if (c < w->left || c + len - 1 > w->right) return 0; *at = s*2; }
  return 1; }
static inline int banned(int t, long at) { for (ban *b = bans[t]; b; b = b->next) if (b->at == at) return 1; return 0; }
static inline int fits_c(const int *g, const wrd *w, long at, int loose)
{ long step = at & 1 ? W : 1, side = at & 1 ? 1 : W, c = at >> 1;
  if (g[c - step] > 0) return 0;
  for (int i = 0; i < w->len; i++, c += step)
    if (g[c] == 0) { if (!loose && (g[c - side] > 0 || g[c + side] > 0)) return 0; }
    else if (g[c] != w->l[i]) return 0;
  return g[c] <= 0; }
static int count2(int t, int from, int n)
{ long at;
  for (int p = np - 1; p >= from; p--) { xl *x = crossings_c(t, pid[p]);
    for (int k = 0; k < x->n; k++) {

      if (crossing_at_c(pat[p], x->d[k], wd[t].len, cur_win, &at) && !banned(t, at) && fits_c(cellv, &wd[t], at, 0) && ++n == 2) return 2; } }
  return n; }

static int collect_c(int t, const wn *w, int loose, long *out, int n)
{ long at; int n0 = n;
  for (int p = np - 1; p >= 0; p--) { xl *x = crossings_c(t, pid[p]);
    for (int k = 0; k < x->n; k++) if (crossing_at_c(pat[p], x->d[k], wd[t].len, w, &at) && !banned(t, at)) {
      int dup = 0; for (int j = n0; j < n; j++) if (out[j] == at) { dup = 1; break; }
      if (!dup && fits_c(cellv, &wd[t], at, loose)) out[n++] = at; } }
  return n; }
static uint64_t write_c(int *g, const wrd *w, long at)
{ long step = at & 1 ? W : 1, c = at >> 1; uint64_t m = 0; g[c - step]--;
  for (int i = 0; i < w->len; i++, c += step) if (g[c] == 0) { g[c] = w->l[i]; m |= 1ull << i; }
  g[c]--; return m; }
static void unwrite_c(int *g, const wrd *w, long at, uint64_t m)
{ long step = at & 1 ? W : 1, c = at >> 1; g[c - step]++;
  for (int i = 0; i < w->len; i++, c += step) if (m >> i & 1) g[c] = 0;
  g[c]++; }
static wn narrow_c(wn w, long at, int len)
{ long s = (at >> 1) - 1, r = s / W, c = s % W, v;
  if (at & 1) { if ((v = (r + len - N_)*W + 1) > w.top) w.top = v; if ((v = (r + N_)*W) < w.bottom) w.bottom = v; }
  else { if ((v = c + len - N_) > w.left) w.left = v; if ((v = c + N_ - 1) < w.right) w.right = v; }
  return w; }
static void push_ban(int t, long at) { ban *b = malloc(sizeof *b); b->at = at; b->next = bans[t]; bans[t] = b; }
static void pop_ban(int t) { ban *b = bans[t]; bans[t] = b->next; free(b); }
static int drop(const int *a, int n, int t, int *b) { int m = 0; for (int i = 0; i < n; i++) if (a[i] != t) b[m++] = a[i]; return m; }

static int complete_c(void)
{ long minr = W, minc = W, maxr = 0, maxc = 0;
  for (int i = 0; i < np; i++) { long s = (pat[i] >> 1) - 1, e = s + (wd[pid[i]].len - 1) * (pat[i] & 1 ? W : 1);
    if (s / W < minr) minr = s / W; if (s % W < minc) minc = s % W; if (e / W > maxr) maxr = e / W; if (e % W > maxc) maxc = e % W; }
  static int cover[MAXC]; memset(cover, 0, (W*W + 1) * sizeof(int)); out_reward = 0;
  for (int i = 0; i < np; i++) { long s = (pat[i] >> 1) - 1; out_id[i] = pid[i]; out_at[i] = ((s / W - minr)*N_ + s % W - minc + 1)*2 + (pat[i] & 1);
    if (!counting) for (int k = 0; k < wd[pid[i]].len; k++) cover[s + k * (pat[i] & 1 ? W : 1)]++; }
  if (!counting) { for (int i = 0; i < np; i++) { int c = 0, len = wd[pid[i]].len, cap = (len + 1) / 2; long s = (pat[i] >> 1) - 1;
      for (int k = 0; k < len; k++) c += cover[s + k * (pat[i] & 1 ? W : 1)] > 1;
      out_reward += 5 * (c < cap ? c : cap) + c; }
    return 1; }
  layouts++; placements += 2 * (N_ - (maxr - minr)) * (N_ - (maxc - minc));
  HASH(1000003); for (int i = np; i--; ) { HASH(out_id[i]); HASH(out_at[i]); }
  return 0; }

/* has_legal_order/2 */
typedef struct key { struct key *next; int n, ids[]; } key;
static key *dead;
static int lg[MAXC];
static int order_c(const int *left, int n, int first)          /* indexes into pid/pat */
{ if (!n) return 1;
  for (key *k = dead; k; k = k->next) if (k->n == n && !memcmp(k->ids, left, n * sizeof(int))) return 0;
  for (int i = 0; i < n; i++) { const wrd *w = &wd[pid[left[i]]]; long at = pat[left[i]], step = at & 1 ? W : 1; int ok = first;
    for (int k = 0; !ok && k < w->len; k++) ok = lg[(at >> 1) + k*step] > 0;
    if (!ok || !fits_c(lg, w, at, 0)) continue;
    int rest[MAXW]; memcpy(rest, left, i * sizeof(int)); memcpy(rest + i, left + i + 1, (n - i - 1) * sizeof(int));
    uint64_t m = write_c(lg, w, at);
    if (order_c(rest, n - 1, 0)) return 1;
    unwrite_c(lg, w, at, m); }
  key *k = malloc(sizeof *k + n * sizeof(int)); k->n = n; memcpy(k->ids, left, n * sizeof(int)); k->next = dead; dead = k;
  return 0; }
static int legal_order_c(void)
{ int all[MAXW], ok; for (int i = 0; i < np; i++) all[i] = np - 1 - i;
  memset(lg, 0, (W*W + 1) * sizeof(int)); ok = order_c(all, np, 1);
  while (dead) { key *k = dead; dead = k->next; free(k); }
  return ok; }

static int loosely(const int *ws, int n, const debt *ds, int nd, wn win);
static int put_loose(int t, long at, const debt *ds, int nd, const int *ws, int n, wn win)
{ if (nodes >= maxn) return 2;
  nodes++;
  if (!fits_c(cellv, &wd[t], at, 1)) return 0;
  HASH(at); HASH(t);
  const wrd *w = &wd[t]; long step = at & 1 ? W : 1, side = at & 1 ? 1 : W, c = at >> 1, s = c;
  debt nds[2*MAXL + 256]; int m = 0;
  for (int i = 0; i < w->len; i++, c += step) if (cellv[c] == 0) {
    if (cellv[c - side] > 0) nds[m++] = (debt){ c - side, c };
    if (cellv[c + side] > 0) nds[m++] = (debt){ c, c + side }; }
#define COV(x) ((x) >= s && ((at & 1) ? ((x) - s) % W == 0 && (x) < s + w->len*W : (x) < s + w->len))
  for (int i = 0; i < nd; i++) if (!(COV(ds[i].a) && COV(ds[i].b))) nds[m++] = ds[i];
  int rest[MAXW], k = drop(ws, n, t, rest); uint64_t msk = write_c(cellv, w, at);
  pid[np] = t; pat[np++] = at;
  int r = loosely(rest, k, nds, m, narrow_c(win, at, w->len));
  np--;
  if (!r) unwrite_c(cellv, w, at, msk);
  return r; }
static int loosely(const int *ws, int n, const debt *ds, int nd, wn win)
{ int r = 0;
  if (!n) return nd ? 0 : legal_order_c() ? complete_c() : 0;
  if (!nd) {
    long at[2048]; int who[2048], m = 0;
    for (int i = 0; i < n; i++) { int m1 = collect_c(ws[i], &win, 1, at, m); while (m < m1) who[m++] = ws[i]; }
    int i = 0;
    for (; i < m && !(r = put_loose(who[i], at[i], ds, 0, ws, n, win)); i++) push_ban(who[i], at[i]);
    if (!r) while (i--) pop_ban(who[i]);
    return r; }
  long c1 = ds[0].a, step = ds[0].b - c1; int l1 = cellv[c1], l2 = cellv[ds[0].b];
  for (int i = 0; i < n; i++) { const wrd *w = &wd[ws[i]];
    for (int o = 0; o + 1 < w->len; o++) if (w->l[o] == l1 && w->l[o + 1] == l2) {
      long s = c1 - o*step, at;
      if (step == 1) { long c = (s - 1) % W; if (c < win.left || c + w->len - 1 > win.right) continue; at = s*2; }
      else { if (s < win.top || s + W*(w->len - 1) > win.bottom) continue; at = s*2 + 1; }
      if (!banned(ws[i], at) && (r = put_loose(ws[i], at, ds, nd, ws, n, win))) return r; } }
  return 0; }

static int place_all_c(const int *ws, int n, wn win)
{ if (!n) return complete_c();
  if (nodes >= maxn) return 2;
  nodes++;
  int old[MAXW], ones[MAXW], twos[MAXW], n1 = 0, n2 = 0, r = 0;
  cur_win = &win;
  for (int i = 0; i < n; i++) { int t = ws[i], o = old[i] = cnt[t], c;
    c = o < 0 ? count2(t, 0, 0) : !crossings_c(t, pid[np - 1])->n ? o : count2(t, o ? 0 : np - 1, 0);
    cnt[t] = c; if (c == 1) ones[n1++] = t; else if (c) twos[n2++] = t; }
#ifdef C2_DIGEST
  plain++; HASH(1000001); for (int i = 0; i < n1; i++) HASH(ones[i]); HASH(1000002); for (int i = 0; i < n2; i++) HASH(twos[i]);
#endif
  if (shuffle) { permute(ones, n1); permute(twos, n2); }
  memcpy(ones + n1, twos, n2 * sizeof(int)); n1 += n2;
  int nb[MAXW], rest[MAXW], i;
  for (i = 0; i < n1; i++) { int t = ones[i]; long at[1024]; int m = collect_c(t, &win, 0, at, 0), k = drop(ws, n, t, rest);
    nb[i] = 0;
    for (int j = 0; j < m; j++) {
      HASH(at[j]); HASH(t);
      uint64_t msk = write_c(cellv, &wd[t], at[j]); pid[np] = t; pat[np++] = at[j];
      if ((r = place_all_c(rest, k, narrow_c(win, at[j], wd[t].len)))) return r;
      np--; unwrite_c(cellv, &wd[t], at[j], msk); push_ban(t, at[j]); nb[i]++; } }
  if (n >= 2 && (r = loosely(ws, n, NULL, 0, win))) return r;
  while (i--) while (nb[i]--) pop_ban(ones[i]);
  for (i = 0; i < n; i++) cnt[ws[i]] = old[i];
  return 0; }

/* 0 exhausted, 1 placed (out_id, out_at, oldest first), 2 node limit */
static int c2_search(const char *s, long first, long N, long max, int sh, uint64_t seed0)
{ for (int i = 1; i <= K; i++) { while (bans[i]) pop_ban(i); for (int j = 1; j <= K; j++) { free(xs[i][j]); xs[i][j] = NULL; } }
  K = 1; wd[1].len = 0; wd[1].id = 1;
  for (; *s; s++) if (*s == ' ') wd[++K].len = 0; else wd[K].l[wd[K].len++] = (unsigned char)*s;
  N_ = N; W = 2*N + 1; maxn = max; shuffle = sh; rng = seed0; nodes = layouts = placements = 0; np = 0;
#ifdef C2_DIGEST
  digest = 0xCBF29CE484222325ull; plain = 0;
#endif
  if (wd[first].len > N) return 0;
  memset(cellv, 0, sizeof(int) * (W*W + 1)); memset(cnt, -1, sizeof cnt);
  int ws[MAXW], n = 0; for (int i = 1; i <= K; i++) if (i != first) ws[n++] = i;
  pid[0] = first; pat[0] = (N*W + N + 1)*2; np = 1; write_c(cellv, &wd[first], pat[0]);
  return place_all_c(ws, n, (wn){ W + 1, 2*N*W, wd[first].len, 2*N - 1 }); }
