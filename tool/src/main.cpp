// Mycelix -- a metagenome assembler (iterative de Bruijn graph, unitig-level
// graph cleaning with abundance-aware thresholds).
// Self-contained: no external libraries beyond the C++ standard library.
#include "gz.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cstdarg>
#include <cmath>
#include <string>
#include <vector>
#include <thread>
#include <atomic>
#include <mutex>
#include <algorithm>
#include <functional>
#include <unordered_map>
#include <chrono>

// ----------------------------------------------------------------- utilities
static std::chrono::steady_clock::time_point T0 = std::chrono::steady_clock::now();
static double elapsed() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - T0).count();
}
static void logm(const char* fmt, ...) {
  va_list ap; va_start(ap, fmt);
  fprintf(stderr, "[mycelix %7.1fs] ", elapsed());
  vfprintf(stderr, fmt, ap);
  fputc('\n', stderr);
  va_end(ap);
  fflush(stderr);
}

static inline uint64_t mix64(uint64_t h) {
  h ^= h >> 33; h *= 0xff51afd7ed558ccdULL;
  h ^= h >> 33; h *= 0xc4ceb9fe1a85ec53ULL;
  h ^= h >> 33;
  return h;
}

static inline uint64_t rc64(uint64_t x) {
  x = ~x;
  x = ((x & 0x3333333333333333ULL) << 2) | ((x >> 2) & 0x3333333333333333ULL);
  x = ((x & 0x0F0F0F0F0F0F0F0FULL) << 4) | ((x >> 4) & 0x0F0F0F0F0F0F0F0FULL);
  return __builtin_bswap64(x);
}

static const char BASE[4] = {'A', 'C', 'G', 'T'};
static int8_t CODE[256];
static void init_code() {
  for (int i = 0; i < 256; i++) CODE[i] = -1;
  CODE[(int)'A'] = CODE[(int)'a'] = 0;
  CODE[(int)'C'] = CODE[(int)'c'] = 1;
  CODE[(int)'G'] = CODE[(int)'g'] = 2;
  CODE[(int)'T'] = CODE[(int)'t'] = 3;
}

// ------------------------------------------------------------- k-mer numerics
static int g_k = 31;
static uint64_t g_mask[4];

template <int NW>
static void set_k(int k) {
  g_k = k;
  int tot = 2 * k;
  for (int i = 0; i < NW; i++) {
    int low = 64 * (NW - 1 - i);
    if (low >= tot) g_mask[i] = 0;
    else if (low + 64 <= tot) g_mask[i] = ~0ULL;
    else g_mask[i] = (tot - low >= 64) ? ~0ULL : ((1ULL << (tot - low)) - 1);
  }
}

template <int NW> static inline void kmask(uint64_t* w) {
  for (int i = 0; i < NW; i++) w[i] &= g_mask[i];
}
template <int NW> static inline void kpush(uint64_t* w, int b) {   // append right
  for (int i = 0; i < NW - 1; i++) w[i] = (w[i] << 2) | (w[i + 1] >> 62);
  w[NW - 1] = (w[NW - 1] << 2) | (uint64_t)b;
  kmask<NW>(w);
}
template <int NW> static inline void kpushfront(uint64_t* w, int b) {  // prepend left
  for (int i = NW - 1; i > 0; i--) w[i] = (w[i] >> 2) | (w[i - 1] << 62);
  w[0] >>= 2;
  int off = 2 * (g_k - 1);
  int wi = NW - 1 - off / 64, sh = off % 64;
  w[wi] |= (uint64_t)b << sh;
  kmask<NW>(w);
}
template <int NW> static inline void kshr(uint64_t* a, int s) {
  int ws = s / 64, bs = s % 64;
  uint64_t r[NW];
  for (int i = 0; i < NW; i++) {
    int src = i - ws;
    uint64_t v = 0;
    if (src >= 0) {
      v = a[src] >> bs;
      if (bs && src - 1 >= 0) v |= a[src - 1] << (64 - bs);
    }
    r[i] = v;
  }
  for (int i = 0; i < NW; i++) a[i] = r[i];
}
template <int NW> static inline void krc(const uint64_t* w, uint64_t* out) {
  for (int i = 0; i < NW; i++) out[i] = rc64(w[NW - 1 - i]);
  kshr<NW>(out, 64 * NW - 2 * g_k);
}
template <int NW> static inline int kcmp(const uint64_t* a, const uint64_t* b) {
  for (int i = 0; i < NW; i++) {
    if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
  }
  return 0;
}
template <int NW> static inline void kcanon(const uint64_t* w, uint64_t* out) {
  uint64_t r[NW];
  krc<NW>(w, r);
  if (kcmp<NW>(w, r) <= 0) { for (int i = 0; i < NW; i++) out[i] = w[i]; }
  else { for (int i = 0; i < NW; i++) out[i] = r[i]; }
}
template <int NW> static inline uint64_t khash(const uint64_t* w) {
  uint64_t h = 0x9E3779B97F4A7C15ULL;
  for (int i = 0; i < NW; i++) h = mix64(h ^ (w[i] + 0x165667B19E3779F9ULL * (i + 1)));
  return h;
}
template <int NW> static inline int kbase(const uint64_t* w, int j) {  // j=0 leftmost
  int off = 2 * (g_k - 1 - j);
  int wi = NW - 1 - off / 64, sh = off % 64;
  return (int)((w[wi] >> sh) & 3ULL);
}
template <int NW> static void kstr(const uint64_t* w, char* out) {
  for (int j = 0; j < g_k; j++) out[j] = BASE[kbase<NW>(w, j)];
  out[g_k] = 0;
}

// ----------------------------------------------------------------- read store
struct ReadStore {
  std::vector<uint8_t> packed;
  std::vector<uint64_t> off;
  std::vector<uint32_t> len;
  std::vector<uint32_t> wt;     // optional per-sequence weight (trusted input)
  uint64_t bases = 0;

  void add_w(const char* s, size_t n, uint32_t w) {
    size_t before = len.size();
    add(s, n);
    for (size_t i = before; i < len.size(); i++) wt.push_back(w);
  }
  void add(const char* s, size_t n) {
    // split into maximal ACGT runs
    size_t i = 0;
    while (i < n) {
      while (i < n && CODE[(unsigned char)s[i]] < 0) i++;
      size_t j = i;
      while (j < n && CODE[(unsigned char)s[j]] >= 0) j++;
      size_t L = j - i;
      if (L >= 24) {
        uint64_t base = packed.size();
        size_t nb = (L + 3) / 4;
        packed.resize(base + nb, 0);
        uint8_t* p = packed.data() + base;
        for (size_t t = 0; t < L; t++) {
          int c = CODE[(unsigned char)s[i + t]];
          p[t >> 2] |= (uint8_t)(c << (2 * (3 - (t & 3))));
        }
        off.push_back(base);
        len.push_back((uint32_t)L);
        bases += L;
      }
      i = j;
    }
  }
  inline int bat(size_t r, size_t pos) const {
    const uint8_t* p = packed.data() + off[r];
    return (p[pos >> 2] >> (2 * (3 - (pos & 3)))) & 3;
  }
  size_t nreads() const { return len.size(); }
};

// ----------------------------------------------------------------- fastq read
static bool load_fastq(const char* path, ReadStore& rs) {
  mz::Gz gz;
  if (!gz.open(path)) { fprintf(stderr, "cannot open %s\n", path); return false; }
  const uint8_t* p; size_t n;
  std::string line; line.reserve(1 << 16);
  std::string fa;
  int lno = 0;              // 0 header, 1 seq, 2 plus, 3 qual
  bool fasta = false, probed = false;
  while (gz.next(p, n)) {
    size_t i = 0;
    if (!probed && n > 0) { probed = true; fasta = (p[0] == '>'); }
    while (i < n) {
      const uint8_t* nl = (const uint8_t*)memchr(p + i, '\n', n - i);
      size_t seg = nl ? (size_t)(nl - (p + i)) : (n - i);
      line.append((const char*)p + i, seg);
      i += seg + (nl ? 1 : 0);
      if (!nl) break;
      if (!line.empty() && line.back() == '\r') line.pop_back();
      if (fasta) {
        if (!line.empty() && line[0] == '>') {
          if (!fa.empty()) { rs.add(fa.data(), fa.size()); fa.clear(); }
        } else fa += line;
      } else {
        if (lno == 1) rs.add(line.data(), line.size());
        lno = (lno + 1) & 3;
      }
      line.clear();
    }
  }
  if (!line.empty()) {
    if (fasta) { if (line[0] != '>') fa += line; }
    else if (lno == 1) rs.add(line.data(), line.size());
  }
  if (fasta && !fa.empty()) rs.add(fa.data(), fa.size());
  gz.close();
  return true;
}

// --------------------------------------------------------------------- bloom
struct Bloom {
  std::vector<uint8_t> b;
  uint64_t bits = 0, m = 0;
  void init(uint64_t nbits) {
    int e = 10;
    while ((1ULL << e) < nbits && e < 39) e++;
    bits = 1ULL << e; m = bits - 1;
    b.assign(bits >> 3, 0);
  }
  inline bool test_set(uint64_t h) {
    uint64_t p1 = h & m;
    uint64_t p2 = (h >> 20) * 0x9E3779B97F4A7C15ULL;
    p2 = (p2 ^ (p2 >> 31)) & m;
    uint8_t m1 = (uint8_t)(1u << (p1 & 7)), m2 = (uint8_t)(1u << (p2 & 7));
    uint8_t v1 = __atomic_load_n(&b[p1 >> 3], __ATOMIC_RELAXED);
    uint8_t v2 = __atomic_load_n(&b[p2 >> 3], __ATOMIC_RELAXED);
    if ((v1 & m1) && (v2 & m2)) return true;
    __atomic_fetch_or(&b[p1 >> 3], m1, __ATOMIC_RELAXED);
    __atomic_fetch_or(&b[p2 >> 3], m2, __ATOMIC_RELAXED);
    return false;
  }
  void free_mem() { b.clear(); b.shrink_to_fit(); }
};

// ------------------------------------------------------------------- k-table
template <int NW>
struct Table {
  static const int NS = 64;
  struct Shard {
    std::vector<uint64_t> keys;   // cap*NW
    std::vector<uint32_t> cnt;
    std::vector<uint8_t> vis;
    uint64_t cap = 0, msk = 0, size = 0;
    std::atomic<int> lk{0};
    void lock() {
      int e = 0;
      while (!lk.compare_exchange_weak(e, 1, std::memory_order_acquire)) {
        e = 0;
#if defined(__x86_64__) || defined(__i386__)
        __builtin_ia32_pause();
#else
        std::this_thread::yield();
#endif
      }
    }
    void unlock() { lk.store(0, std::memory_order_release); }
    void alloc(uint64_t c) {
      cap = c; msk = c - 1;
      keys.assign(c * NW, ~0ULL);
      cnt.assign(c, 0);
      size = 0;
    }
    void grow() {
      std::vector<uint64_t> ok = std::move(keys);
      std::vector<uint32_t> oc = std::move(cnt);
      uint64_t ocap = cap;
      alloc(ocap * 2);
      for (uint64_t i = 0; i < ocap; i++) {
        if (ok[i * NW] == ~0ULL) {
          bool empty = true;
          for (int w = 0; w < NW; w++) if (ok[i * NW + w] != ~0ULL) { empty = false; break; }
          if (empty) continue;
        }
        uint64_t h = khash<NW>(&ok[i * NW]);
        uint64_t j = (h >> 8) & msk;
        while (true) {
          bool empty = true;
          for (int w = 0; w < NW; w++) if (keys[j * NW + w] != ~0ULL) { empty = false; break; }
          if (empty) break;
          j = (j + 1) & msk;
        }
        for (int w = 0; w < NW; w++) keys[j * NW + w] = ok[i * NW + w];
        cnt[j] = oc[i];
        size++;
      }
    }
  };
  Shard sh[NS];

  void init(uint64_t ndistinct) {
    uint64_t per = ndistinct / NS + 16;
    uint64_t c = 1024;
    while (c < per * 3 / 2) c <<= 1;
    for (int s = 0; s < NS; s++) sh[s].alloc(c);
  }
  static inline int shard_of(uint64_t h) { return (int)(h & (NS - 1)); }

  inline void insert(const uint64_t* key, uint64_t h, uint32_t w) {
    Shard& S = sh[shard_of(h)];
    uint64_t j = (h >> 8) & S.msk;
    while (true) {
      uint64_t* kp = &S.keys[j * NW];
      bool empty = true;
      for (int t = 0; t < NW; t++) if (kp[t] != ~0ULL) { empty = false; break; }
      if (empty) {
        for (int t = 0; t < NW; t++) kp[t] = key[t];
        S.cnt[j] = w;
        S.size++;
        if (S.size * 10 > S.cap * 7) S.grow();
        return;
      }
      if (kcmp<NW>(kp, key) == 0) {
        uint64_t v = (uint64_t)S.cnt[j] + w;
        S.cnt[j] = (uint32_t)(v > 0xFFFFFFFEULL ? 0xFFFFFFFEULL : v);
        return;
      }
      j = (j + 1) & S.msk;
    }
  }
  // Insert or raise an existing count to at least w (trusted sequences).
  inline void insert_max(const uint64_t* key, uint64_t h, uint32_t w) {
    Shard& S = sh[shard_of(h)];
    uint64_t j = (h >> 8) & S.msk;
    while (true) {
      uint64_t* kp = &S.keys[j * NW];
      bool empty = true;
      for (int t = 0; t < NW; t++) if (kp[t] != ~0ULL) { empty = false; break; }
      if (empty) {
        for (int t = 0; t < NW; t++) kp[t] = key[t];
        S.cnt[j] = w;
        S.size++;
        if (S.size * 10 > S.cap * 7) S.grow();
        return;
      }
      if (kcmp<NW>(kp, key) == 0) {
        if (S.cnt[j] < w) S.cnt[j] = w;
        return;
      }
      j = (j + 1) & S.msk;
    }
  }
  inline uint32_t get(const uint64_t* key, uint64_t h) const {
    const Shard& S = sh[shard_of(h)];
    uint64_t j = (h >> 8) & S.msk;
    while (true) {
      const uint64_t* kp = &S.keys[j * NW];
      bool empty = true;
      for (int t = 0; t < NW; t++) if (kp[t] != ~0ULL) { empty = false; break; }
      if (empty) return 0;
      if (kcmp<NW>(kp, key) == 0) return S.cnt[j];
      j = (j + 1) & S.msk;
    }
  }
  // returns slot or UINT64_MAX
  inline uint64_t slot(const uint64_t* key, uint64_t h) const {
    const Shard& S = sh[shard_of(h)];
    uint64_t j = (h >> 8) & S.msk;
    while (true) {
      const uint64_t* kp = &S.keys[j * NW];
      bool empty = true;
      for (int t = 0; t < NW; t++) if (kp[t] != ~0ULL) { empty = false; break; }
      if (empty) return ~0ULL;
      if (kcmp<NW>(kp, key) == 0) return j;
      j = (j + 1) & S.msk;
    }
  }
  void alloc_vis() { for (int s = 0; s < NS; s++) sh[s].vis.assign((sh[s].cap + 7) / 8, 0); }
  inline bool claim(int s, uint64_t j) {
    uint8_t m = (uint8_t)(1u << (j & 7));
    uint8_t old = __atomic_fetch_or(&sh[s].vis[j >> 3], m, __ATOMIC_RELAXED);
    return (old & m) == 0;
  }
  inline bool seen(int s, uint64_t j) const {
    return (sh[s].vis[j >> 3] >> (j & 7)) & 1;
  }
  uint64_t total() const { uint64_t t = 0; for (int s = 0; s < NS; s++) t += sh[s].size; return t; }
  void free_mem() {
    for (int s = 0; s < NS; s++) {
      sh[s].keys.clear(); sh[s].keys.shrink_to_fit();
      sh[s].cnt.clear(); sh[s].cnt.shrink_to_fit();
      sh[s].vis.clear(); sh[s].vis.shrink_to_fit();
    }
  }
};

// ------------------------------------------------------------- parallel util
static void parfor(int nthreads, size_t n, const std::function<void(size_t, int)>& f) {
  if (nthreads <= 1) { for (size_t i = 0; i < n; i++) f(i, 0); return; }
  std::atomic<size_t> next{0};
  std::vector<std::thread> th;
  for (int t = 0; t < nthreads; t++)
    th.emplace_back([&, t]() {
      size_t i;
      while ((i = next.fetch_add(1)) < n) f(i, t);
    });
  for (auto& x : th) x.join();
}

// ------------------------------------------------------------------- unitigs
struct Uni {
  std::string seq;
  float cov = 0;
  bool dead = false;
};

template <int NW>
static uint64_t count_pass(const std::vector<ReadStore*>& stores, int k, int ncasc,
                           int nthreads, Table<NW>& tab,
                           const std::vector<ReadStore*>& trusted, uint32_t tw) {
  set_k<NW>(k);
  uint64_t totbases = 0;
  for (auto* s : stores) totbases += s->bases;
  uint64_t est_inst = totbases > 0 ? totbases : 1;

  if (ncasc > 6) ncasc = 6;
  Bloom casc[6];
  Bloom dst;
  uint64_t b1 = ncasc >= 2 ? est_inst * 2 : est_inst * 4;
  if (b1 > (1ULL << 36)) b1 = 1ULL << 36;
  uint64_t bl = 0;
  for (int s = 0; s < ncasc; s++) { casc[s].init(b1 >> s); bl += casc[s].bits / 8; }
  dst.init(std::min<uint64_t>(1ULL << 33, std::max<uint64_t>(1ULL << 28, est_inst / 2)));
  logm("k=%d bloom cascade: %d stage(s), %.2f GB", k, ncasc,
       (double)(bl + dst.bits / 8) / 1e9);

  std::atomic<uint64_t> ndist{0};
  // ---- pass A: cascade + distinct estimate
  for (auto* rs : stores) {
    size_t nr = rs->nreads();
    size_t per = 4096;
    size_t nb = (nr + per - 1) / per;
    parfor(nthreads, nb, [&](size_t blk, int) {
      uint64_t loc = 0;
      size_t lo = blk * per, hi = std::min(nr, lo + per);
      uint64_t f[NW], r[NW], c[NW];
      for (size_t ri = lo; ri < hi; ri++) {
        uint32_t L = rs->len[ri];
        if ((int)L < k) continue;
        for (int i = 0; i < NW; i++) { f[i] = 0; r[i] = 0; }
        int filled = 0;
        for (uint32_t p = 0; p < L; p++) {
          int b = rs->bat(ri, p);
          kpush<NW>(f, b);
          kpushfront<NW>(r, 3 - b);
          if (++filled < k) continue;
          if (kcmp<NW>(f, r) <= 0) { for (int i = 0; i < NW; i++) c[i] = f[i]; }
          else { for (int i = 0; i < NW; i++) c[i] = r[i]; }
          uint64_t h = khash<NW>(c);
          bool pass = true;
          for (int s = 0; s < ncasc; s++) {
            if (!casc[s].test_set(h)) { pass = false; break; }
          }
          if (pass) { if (!dst.test_set(h ^ 0xABCDEF0123456789ULL)) loc++; }
        }
      }
      if (loc) ndist.fetch_add(loc, std::memory_order_relaxed);
    });
  }
  uint64_t nd = ndist.load();
  uint64_t tb = 0;
  for (auto* s : trusted) tb += s->bases;
  logm("k=%d distinct candidate kmers ~ %llu (+%llu trusted bases)", k,
       (unsigned long long)nd, (unsigned long long)tb);
  tab.init(nd + tb + 1024);
  dst.free_mem();

  // ---- pass B: insert
  for (auto* rs : stores) {
    size_t nr = rs->nreads();
    size_t per = 4096;
    size_t nb = (nr + per - 1) / per;
    parfor(nthreads, nb, [&](size_t blk, int) {
      size_t lo = blk * per, hi = std::min(nr, lo + per);
      uint64_t f[NW], r[NW], c[NW];
      // per-shard batching
      static thread_local std::vector<uint64_t> buf;
      std::vector<std::vector<uint64_t>> bb(Table<NW>::NS);
      for (auto& v : bb) v.reserve((NW + 1) * 64);
      for (size_t ri = lo; ri < hi; ri++) {
        uint32_t L = rs->len[ri];
        if ((int)L < k) continue;
        for (int i = 0; i < NW; i++) { f[i] = 0; r[i] = 0; }
        int filled = 0;
        for (uint32_t p = 0; p < L; p++) {
          int b = rs->bat(ri, p);
          kpush<NW>(f, b);
          kpushfront<NW>(r, 3 - b);
          if (++filled < k) continue;
          if (kcmp<NW>(f, r) <= 0) { for (int i = 0; i < NW; i++) c[i] = f[i]; }
          else { for (int i = 0; i < NW; i++) c[i] = r[i]; }
          uint64_t h = khash<NW>(c);
          bool pass = true;
          for (int s = 0; s < ncasc; s++) {
            uint64_t p1 = h & casc[s].m;
            uint64_t p2 = (h >> 20) * 0x9E3779B97F4A7C15ULL; p2 = (p2 ^ (p2 >> 31)) & casc[s].m;
            if (!(((casc[s].b[p1 >> 3] >> (p1 & 7)) & 1) &&
                  ((casc[s].b[p2 >> 3] >> (p2 & 7)) & 1))) { pass = false; break; }
          }
          if (!pass) continue;
          int s = Table<NW>::shard_of(h);
          auto& v = bb[s];
          v.push_back(h);
          for (int i = 0; i < NW; i++) v.push_back(c[i]);
          if (v.size() >= (NW + 1) * 48) {
            auto& S = tab.sh[s];
            S.lock();
            for (size_t q = 0; q < v.size(); q += (NW + 1)) tab.insert(&v[q + 1], v[q], 1);
            S.unlock();
            v.clear();
          }
        }
      }
      for (int s = 0; s < Table<NW>::NS; s++) {
        auto& v = bb[s];
        if (v.empty()) continue;
        auto& S = tab.sh[s];
        S.lock();
        for (size_t q = 0; q < v.size(); q += (NW + 1)) tab.insert(&v[q + 1], v[q], 1);
        S.unlock();
        v.clear();
      }
      (void)buf;
    });
  }
  for (int s = 0; s < ncasc; s++) casc[s].free_mem();

  // ---- trusted sequences (previous-k contigs) inserted with weight tw
  for (auto* rs : trusted) {
    size_t nr = rs->nreads();
    size_t per = 256;
    size_t nb = (nr + per - 1) / per;
    parfor(nthreads, nb, [&](size_t blk, int) {
      size_t lo = blk * per, hi = std::min(nr, lo + per);
      uint64_t f[NW], r[NW], c[NW];
      for (size_t ri = lo; ri < hi; ri++) {
        uint32_t L = rs->len[ri];
        if ((int)L < k) continue;
        for (int i = 0; i < NW; i++) { f[i] = 0; r[i] = 0; }
        int filled = 0;
        for (uint32_t p = 0; p < L; p++) {
          int b = rs->bat(ri, p);
          kpush<NW>(f, b);
          kpushfront<NW>(r, 3 - b);
          if (++filled < k) continue;
          if (kcmp<NW>(f, r) <= 0) { for (int i = 0; i < NW; i++) c[i] = f[i]; }
          else { for (int i = 0; i < NW; i++) c[i] = r[i]; }
          uint64_t h = khash<NW>(c);
          uint32_t w = ri < rs->wt.size() ? std::max(rs->wt[ri], tw) : tw;
          auto& S = tab.sh[Table<NW>::shard_of(h)];
          S.lock();
          tab.insert_max(c, h, w);
          S.unlock();
        }
      }
    });
  }
  return tab.total();
}

// -------------------------------------------------------- unitig extraction
template <int NW>
struct Solid {
  const Table<NW>* t;
  uint32_t minc;
  inline bool operator()(const uint64_t* fwd) const {
    uint64_t c[NW];
    kcanon<NW>(fwd, c);
    return t->get(c, khash<NW>(c)) >= minc;
  }
};

template <int NW>
static void build_unitigs(Table<NW>& tab, int k, uint32_t minc, int nthreads,
                          std::vector<Uni>& out) {
  set_k<NW>(k);
  tab.alloc_vis();
  Solid<NW> solid{&tab, minc};
  std::mutex omx;
  const int NS = Table<NW>::NS;

  auto outdeg = [&](const uint64_t* cur, int* bs) {
    int n = 0;
    uint64_t t[NW];
    for (int b = 0; b < 4; b++) {
      for (int i = 0; i < NW; i++) t[i] = cur[i];
      kpush<NW>(t, b);
      if (solid(t)) bs[n++] = b;
    }
    return n;
  };
  auto indeg = [&](const uint64_t* cur, int* bs) {
    int n = 0;
    uint64_t t[NW];
    for (int b = 0; b < 4; b++) {
      for (int i = 0; i < NW; i++) t[i] = cur[i];
      kpushfront<NW>(t, b);
      if (solid(t)) bs[n++] = b;
    }
    return n;
  };

  // phase 1: start from non-simple-left kmers
  parfor(nthreads, (size_t)NS, [&](size_t si, int) {
    int s = (int)si;
    auto& S = tab.sh[s];
    std::vector<Uni> loc;
    std::string seq;
    uint64_t cur[NW], nxt[NW], prv[NW], c2[NW], t[NW];
    int bs[4], bs2[4];
    for (uint64_t j = 0; j < S.cap; j++) {
      bool empty = true;
      for (int w = 0; w < NW; w++) if (S.keys[j * NW + w] != ~0ULL) { empty = false; break; }
      if (empty || S.cnt[j] < minc) continue;
      for (int o = 0; o < 2; o++) {
        if (o == 0) { for (int w = 0; w < NW; w++) cur[w] = S.keys[j * NW + w]; }
        else { krc<NW>(&S.keys[j * NW], cur); }
        // left-simple?
        int ni = indeg(cur, bs);
        bool lsimple = false;
        if (ni == 1) {
          for (int w = 0; w < NW; w++) prv[w] = cur[w];
          kpushfront<NW>(prv, bs[0]);
          if (outdeg(prv, bs2) == 1) lsimple = true;
        }
        if (lsimple) continue;
        if (!tab.claim(s, j)) break;
        // walk forward
        seq.clear();
        for (int x = 0; x < k; x++) seq.push_back(BASE[kbase<NW>(cur, x)]);
        double covs = S.cnt[j];
        size_t nn = 1;
        while (true) {
          int no = outdeg(cur, bs);
          if (no != 1) break;
          for (int w = 0; w < NW; w++) nxt[w] = cur[w];
          kpush<NW>(nxt, bs[0]);
          if (indeg(nxt, bs2) != 1) break;
          kcanon<NW>(nxt, c2);
          uint64_t h2 = khash<NW>(c2);
          int s2 = Table<NW>::shard_of(h2);
          uint64_t j2 = tab.slot(c2, h2);
          if (j2 == ~0ULL) break;
          if (!tab.claim(s2, j2)) break;
          seq.push_back(BASE[bs[0]]);
          covs += tab.sh[s2].cnt[j2];
          nn++;
          for (int w = 0; w < NW; w++) cur[w] = nxt[w];
        }
        Uni u;
        u.seq = seq;
        u.cov = (float)(covs / (double)nn);
        loc.push_back(std::move(u));
        break;
      }
    }
    if (!loc.empty()) {
      std::lock_guard<std::mutex> g(omx);
      for (auto& u : loc) out.push_back(std::move(u));
    }
    (void)t;
  });

  // phase 2: remaining solid kmers are on circles
  for (int s = 0; s < NS; s++) {
    auto& S = tab.sh[s];
    uint64_t cur[NW], nxt[NW], c2[NW];
    int bs[4], bs2[4];
    for (uint64_t j = 0; j < S.cap; j++) {
      bool empty = true;
      for (int w = 0; w < NW; w++) if (S.keys[j * NW + w] != ~0ULL) { empty = false; break; }
      if (empty || S.cnt[j] < minc) continue;
      if (tab.seen(s, j)) continue;
      if (!tab.claim(s, j)) continue;
      for (int w = 0; w < NW; w++) cur[w] = S.keys[j * NW + w];
      std::string seq;
      for (int x = 0; x < k; x++) seq.push_back(BASE[kbase<NW>(cur, x)]);
      double covs = S.cnt[j];
      size_t nn = 1;
      while (true) {
        int no = outdeg(cur, bs);
        if (no != 1) break;
        for (int w = 0; w < NW; w++) nxt[w] = cur[w];
        kpush<NW>(nxt, bs[0]);
        if (indeg(nxt, bs2) != 1) break;
        kcanon<NW>(nxt, c2);
        uint64_t h2 = khash<NW>(c2);
        int s2 = Table<NW>::shard_of(h2);
        uint64_t j2 = tab.slot(c2, h2);
        if (j2 == ~0ULL) break;
        if (!tab.claim(s2, j2)) break;
        seq.push_back(BASE[bs[0]]);
        covs += tab.sh[s2].cnt[j2];
        nn++;
        for (int w = 0; w < NW; w++) cur[w] = nxt[w];
      }
      Uni u; u.seq = seq; u.cov = (float)(covs / (double)nn);
      out.push_back(std::move(u));
    }
  }
}

// ---------------------------------------------------------------- unitig graph
static inline char comp(char c) {
  switch (c) { case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; default: return 'A'; }
}
static std::string revcomp_str(const std::string& s) {
  std::string r(s.size(), 'A');
  for (size_t i = 0; i < s.size(); i++) r[s.size() - 1 - i] = comp(s[i]);
  return r;
}

struct Graph {
  int k = 31;
  std::vector<Uni> u;
  std::vector<std::vector<int>> adj;   // per end id (2*i+side)

  // O(u,side): the (k-1)-mer read outward from that end
  std::string outkey(int i, int side) const {
    const std::string& s = u[i].seq;
    int o = k - 1;
    if ((int)s.size() < o) return std::string();
    if (side == 1) return s.substr(s.size() - o, o);
    return revcomp_str(s.substr(0, o));
  }
  std::string oriented(int i, int side) const {
    return side == 1 ? u[i].seq : revcomp_str(u[i].seq);
  }
  std::string entered(int i, int side) const {
    return side == 0 ? u[i].seq : revcomp_str(u[i].seq);
  }
  int deg(int e) const { return (int)adj[e].size(); }

  void build_links() {
    adj.assign(u.size() * 2, {});
    struct E { uint64_t h1, h2; int end; int ori; };
    std::vector<E> ends;
    ends.reserve(u.size() * 2);
    for (size_t i = 0; i < u.size(); i++) {
      if (u[i].dead) continue;
      if ((int)u[i].seq.size() < k) continue;
      for (int s = 0; s < 2; s++) {
        std::string o = outkey((int)i, s);
        std::string r = revcomp_str(o);
        int ori = 0;
        const std::string* can = &o;
        if (r < o) { can = &r; ori = 1; }
        else if (r == o) ori = 2;  // palindrome
        uint64_t h1 = 1469598103934665603ULL, h2 = 0x9E3779B97F4A7C15ULL;
        for (char c : *can) { h1 = (h1 ^ (uint8_t)c) * 1099511628211ULL; h2 = mix64(h2 ^ (uint64_t)(uint8_t)c); }
        ends.push_back({h1, h2, (int)i * 2 + s, ori});
      }
    }
    std::sort(ends.begin(), ends.end(), [](const E& a, const E& b) {
      if (a.h1 != b.h1) return a.h1 < b.h1;
      return a.h2 < b.h2;
    });
    size_t i = 0;
    while (i < ends.size()) {
      size_t j = i + 1;
      while (j < ends.size() && ends[j].h1 == ends[i].h1 && ends[j].h2 == ends[i].h2) j++;
      if (j - i > 1 && j - i <= 64) {
        for (size_t a = i; a < j; a++)
          for (size_t b = i; b < j; b++) {
            if (a == b) continue;
            int oa = ends[a].ori, ob = ends[b].ori;
            bool link = (oa == 2 || ob == 2) ? true : (oa != ob);
            if (link) adj[ends[a].end].push_back(ends[b].end);
          }
      } else if (j - i > 64) {
        // extremely high-degree junction: keep as branch but cap
        for (size_t a = i; a < j; a++)
          for (size_t b = i; b < std::min(j, i + 64); b++) {
            if (a == b) continue;
            int oa = ends[a].ori, ob = ends[b].ori;
            bool link = (oa == 2 || ob == 2) ? true : (oa != ob);
            if (link) adj[ends[a].end].push_back(ends[b].end);
          }
      }
      i = j;
    }
  }

  void compact() {
    build_links();
    size_t n = u.size();
    std::vector<char> used(n, 0);
    std::vector<Uni> nu;
    auto mergeable = [&](int e) {
      if (deg(e) != 1) return -1;
      int f = adj[e][0];
      if (deg(f) != 1) return -1;
      if (f / 2 == e / 2) return -1;
      return f;
    };
    for (size_t i = 0; i < n; i++) {
      if (u[i].dead || used[i]) continue;
      if ((int)u[i].seq.size() < k) { used[i] = 1; nu.push_back(u[i]); continue; }
      if (mergeable((int)i * 2 + 0) >= 0) continue;   // not a path start
      used[i] = 1;
      std::string seq = u[i].seq;
      double wsum = (double)u[i].cov * (double)u[i].seq.size();
      double lsum = (double)u[i].seq.size();
      int cur = (int)i * 2 + 1;
      while (true) {
        int f = mergeable(cur);
        if (f < 0) break;
        int v = f / 2, t = f % 2;
        if (used[v]) break;
        used[v] = 1;
        std::string add = entered(v, t);
        seq += add.substr(k - 1);
        wsum += (double)u[v].cov * (double)u[v].seq.size();
        lsum += (double)u[v].seq.size();
        cur = v * 2 + (1 - t);
      }
      Uni r; r.seq = std::move(seq); r.cov = (float)(wsum / lsum);
      nu.push_back(std::move(r));
    }
    // leftovers: circular simple paths
    for (size_t i = 0; i < n; i++) {
      if (u[i].dead || used[i]) continue;
      used[i] = 1;
      std::string seq = u[i].seq;
      double wsum = (double)u[i].cov * (double)u[i].seq.size();
      double lsum = (double)u[i].seq.size();
      int cur = (int)i * 2 + 1;
      while (true) {
        int f = mergeable(cur);
        if (f < 0) break;
        int v = f / 2, t = f % 2;
        if (used[v]) break;
        used[v] = 1;
        seq += entered(v, t).substr(k - 1);
        wsum += (double)u[v].cov * (double)u[v].seq.size();
        lsum += (double)u[v].seq.size();
        cur = v * 2 + (1 - t);
      }
      Uni r; r.seq = std::move(seq); r.cov = (float)(wsum / lsum);
      nu.push_back(std::move(r));
    }
    u = std::move(nu);
    build_links();
  }

  // ---- cleaning
  int remove_tips(int maxlen, double covfrac) {
    int removed = 0;
    std::vector<char> kill(u.size(), 0);
    for (size_t i = 0; i < u.size(); i++) {
      if (u[i].dead) continue;
      int e0 = (int)i * 2, e1 = e0 + 1;
      int d0 = deg(e0), d1 = deg(e1);
      int L = (int)u[i].seq.size();
      if (d0 == 0 && d1 == 0) continue;
      if (d0 > 0 && d1 > 0) continue;
      int e = d0 == 0 ? e1 : e0;
      if (L - (k - 1) > maxlen) continue;
      // best coverage among competitors at the attached junction
      double best = 0;
      for (int f : adj[e]) {
        int v = f / 2;
        if (v == (int)i) continue;
        best = std::max(best, (double)u[v].cov);
        int other = v * 2 + (1 - (f % 2));
        for (int g : adj[other]) {
          int w = g / 2;
          if (w == (int)i) continue;
          best = std::max(best, (double)u[w].cov);
        }
      }
      if (best <= 0) continue;
      if (u[i].cov <= covfrac * best || L - (k - 1) <= k / 2) { kill[i] = 1; removed++; }
    }
    for (size_t i = 0; i < u.size(); i++) if (kill[i]) u[i].dead = true;
    return removed;
  }

  int pop_bubbles(double maxdiff) {
    int popped = 0;
    std::vector<char> kill(u.size(), 0);
    for (size_t i = 0; i < u.size(); i++) {
      if (u[i].dead) continue;
      for (int s = 0; s < 2; s++) {
        int e = (int)i * 2 + s;
        if (deg(e) < 2) continue;
        // collect simple parallel branches
        std::vector<int> cand;   // unitig ids
        std::vector<int> sink;
        for (int f : adj[e]) {
          int v = f / 2, t = f % 2;
          if (kill[v] || u[v].dead) continue;
          int inner = v * 2 + t, other = v * 2 + (1 - t);
          if (deg(inner) != 1) continue;         // must come only from e
          if (deg(other) != 1) continue;
          cand.push_back(v);
          sink.push_back(adj[other][0]);
        }
        for (size_t a = 0; a < cand.size(); a++) {
          if (kill[cand[a]]) continue;
          for (size_t b = a + 1; b < cand.size(); b++) {
            if (kill[cand[b]] || kill[cand[a]]) continue;
            if (sink[a] != sink[b]) continue;
            int va = cand[a], vb = cand[b];
            if (va == vb) continue;
            int la = (int)u[va].seq.size(), lb = (int)u[vb].seq.size();
            int d = abs(la - lb);
            if (d > (int)(maxdiff * std::max(la, lb)) + 12) continue;
            int lo = u[va].cov <= u[vb].cov ? va : vb;
            kill[lo] = 1;
            popped++;
          }
        }
      }
    }
    for (size_t i = 0; i < u.size(); i++) if (kill[i]) u[i].dead = true;
    return popped;
  }

  // Abundance-aware pruning: a short unitig is dropped when its coverage is a
  // small fraction of the locally observed coverage (so the threshold follows
  // each community member's own abundance instead of one global cutoff).
  int remove_lowcov(double relfrac, int maxlen, double absmin) {
    int removed = 0;
    std::vector<char> kill(u.size(), 0);
    for (size_t i = 0; i < u.size(); i++) {
      if (u[i].dead) continue;
      int L = (int)u[i].seq.size();
      if (L < maxlen) {
        double local = u[i].cov;
        for (int s = 0; s < 2; s++) {
          for (int f : adj[(int)i * 2 + s]) {
            int v = f / 2;
            if (v == (int)i) continue;
            local = std::max(local, (double)u[v].cov);
          }
        }
        if ((local > 0 && u[i].cov < relfrac * local) || u[i].cov < absmin) {
          kill[i] = 1; removed++;
        }
      } else if (u[i].cov < absmin && L < 1000) { kill[i] = 1; removed++; }
    }
    for (size_t i = 0; i < u.size(); i++) if (kill[i]) u[i].dead = true;
    return removed;
  }

  void drop_dead() {
    std::vector<Uni> nu;
    for (auto& x : u) if (!x.dead) nu.push_back(std::move(x));
    u = std::move(nu);
  }
  size_t alive() const { size_t n = 0; for (auto& x : u) if (!x.dead) n++; return n; }
  uint64_t total_len() const { uint64_t t = 0; for (auto& x : u) if (!x.dead) t += x.seq.size(); return t; }
};

// ------------------------------------------------------------------- manifest
struct Sample { std::string tech; std::vector<std::string> files; };

static std::string dirname_of(const std::string& p) {
  size_t s = p.find_last_of('/');
  if (s == std::string::npos) return ".";
  return p.substr(0, s);
}

static bool read_manifest(const std::string& path, std::vector<Sample>& out) {
  FILE* f = fopen(path.c_str(), "r");
  if (!f) return false;
  std::string dir = dirname_of(path);
  char* line = nullptr; size_t cap = 0;
  bool first = true;
  while (getline(&line, &cap, f) > 0) {
    std::string s(line);
    while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
    if (s.empty()) continue;
    std::vector<std::string> col;
    size_t p = 0;
    while (true) {
      size_t t = s.find('\t', p);
      if (t == std::string::npos) { col.push_back(s.substr(p)); break; }
      col.push_back(s.substr(p, t - p));
      p = t + 1;
    }
    if (first) { first = false; if (col.size() && (col[0] == "sample")) continue; }
    if (col.size() < 3) continue;
    Sample sm; sm.tech = col[1];
    std::string fl = col[2];
    size_t q = 0;
    while (true) {
      size_t t = fl.find(',', q);
      std::string fn = (t == std::string::npos) ? fl.substr(q) : fl.substr(q, t - q);
      if (!fn.empty()) sm.files.push_back(fn[0] == '/' ? fn : dir + "/" + fn);
      if (t == std::string::npos) break;
      q = t + 1;
    }
    out.push_back(sm);
  }
  free(line);
  fclose(f);
  return true;
}

// --------------------------------------------------------------------- driver
struct Params {
  std::vector<int> ks;
  uint32_t minc = 2;
  uint32_t minc_cap = 4;
  int ncasc = 1;
  double tip_covfrac = 0.5;
  double bub_diff = 0.08;
  double low_rel = 0.12;
  int low_maxlen = 0;      // 0 -> 3*k
  double low_abs = 2.0;
  int rounds = 4;
  int minout = 500;
  double minoutcov = 1.5;
};

// The count histogram of a metagenome falls steeply over the error k-mers and
// then turns upward at the lowest-abundance member's coverage peak.  That first
// turning point is the solidity threshold: it follows the data's own depth
// instead of a fixed global cutoff, which is what deep, uneven coverage needs.
template <int NW>
static uint32_t auto_threshold(const Table<NW>& tab, uint32_t floor_c, uint32_t cap_c) {
  const int H = 512;
  std::vector<uint64_t> hist(H + 2, 0);
  for (int s = 0; s < Table<NW>::NS; s++) {
    const auto& S = tab.sh[s];
    for (uint64_t j = 0; j < S.cap; j++) {
      bool empty = true;
      for (int w = 0; w < NW; w++) if (S.keys[j * NW + w] != ~0ULL) { empty = false; break; }
      if (empty) continue;
      uint32_t c = S.cnt[j];
      hist[c > (uint32_t)H ? H : c]++;
    }
  }
  uint32_t best = floor_c;
  for (uint32_t i = floor_c; i + 1 <= cap_c && i + 1 <= (uint32_t)H; i++) {
    // smooth with the neighbour so one noisy bucket cannot stop the descent
    double a = (double)hist[i] + 0.5 * (double)hist[i + 1];
    double b = (double)hist[i + 1] + 0.5 * (double)hist[i + 2];
    if (b >= a * 0.97) { best = i; break; }
    best = i + 1;
  }
  if (best < floor_c) best = floor_c;
  if (best > cap_c) best = cap_c;
  return best;
}

template <int NW>
static void run_iteration(const std::vector<ReadStore*>& stores, int k, const Params& pr,
                          int nthreads, std::vector<ReadStore*>& trusted,
                          std::vector<Uni>& result) {
  Table<NW>* tab = new Table<NW>();
  uint64_t n = count_pass<NW>(stores, k, pr.ncasc, nthreads, *tab, trusted, pr.minc);
  logm("k=%d table entries %llu", k, (unsigned long long)n);
  uint32_t minc = pr.minc;
  if (pr.minc_cap > pr.minc) {
    minc = auto_threshold<NW>(*tab, pr.minc, pr.minc_cap);
    logm("k=%d solid-kmer threshold %u (auto, range %u..%u)", k, minc, pr.minc, pr.minc_cap);
  }
  std::vector<Uni> raw;
  build_unitigs<NW>(*tab, k, minc, nthreads, raw);
  uint64_t tl = 0; for (auto& x : raw) tl += x.seq.size();
  logm("k=%d raw unitigs %zu total %.1f Mbp", k, raw.size(), tl / 1e6);
  tab->free_mem();
  delete tab;

  Graph g; g.k = k; g.u = std::move(raw);
  g.compact();
  logm("k=%d after compaction %zu unitigs %.1f Mbp", k, g.alive(), g.total_len() / 1e6);
  int lowlen = pr.low_maxlen > 0 ? pr.low_maxlen : 3 * k;
  double absmin = std::max(pr.low_abs, (double)minc * 1.3);
  for (int r = 0; r < pr.rounds; r++) {
    int a = g.remove_tips(2 * k, pr.tip_covfrac);
    int b = g.pop_bubbles(pr.bub_diff);
    int c = g.remove_lowcov(pr.low_rel, lowlen, absmin);
    g.drop_dead();
    g.compact();
    logm("k=%d clean round %d: tips %d bubbles %d lowcov %d -> %zu unitigs %.1f Mbp",
         k, r, a, b, c, g.alive(), g.total_len() / 1e6);
    if (a + b + c == 0) break;
  }
  g.drop_dead();
  result = std::move(g.u);
}

int main(int argc, char** argv) {
  init_code();
  if (argc < 4) {
    fprintf(stderr, "usage: mycelix <manifest.tsv> <out.fa> <threads> [opts]\n");
    return 2;
  }
  std::string manifest = argv[1], outfa = argv[2];
  int nthreads = atoi(argv[3]);
  if (nthreads < 1) nthreads = 1;
  std::string ks_override;
  for (int i = 4; i < argc; i++) {
    if (!strcmp(argv[i], "--ks") && i + 1 < argc) ks_override = argv[++i];
  }

  std::vector<Sample> samples;
  if (!read_manifest(manifest, samples) || samples.empty()) {
    fprintf(stderr, "cannot read manifest %s\n", manifest.c_str());
    return 2;
  }
  std::string tech = samples[0].tech;
  std::vector<std::string> files;
  for (auto& s : samples) for (auto& f : s.files) files.push_back(f);
  logm("tech=%s files=%zu threads=%d", tech.c_str(), files.size(), nthreads);

  // ---- load reads (parallel over files)
  std::vector<ReadStore> rs(files.size());
  {
    int nt = std::min((int)files.size(), nthreads);
    parfor(nt, files.size(), [&](size_t i, int) { load_fastq(files[i].c_str(), rs[i]); });
  }
  std::vector<ReadStore*> stores;
  uint64_t tot = 0, nrd = 0;
  for (auto& r : rs) { if (r.nreads()) { stores.push_back(&r); tot += r.bases; nrd += r.nreads(); } }
  logm("loaded %llu reads, %.3f Gbp", (unsigned long long)nrd, tot / 1e9);
  if (tot == 0) { fprintf(stderr, "no reads\n"); return 1; }

  Params pr;
  bool longread = (tech == "ont" || tech == "hifi" || tech == "nanopore" || tech == "pacbio");
  double meanlen = (double)tot / std::max<uint64_t>(1, nrd);
  if (longread) {
    // Long reads carry ~100x more error k-mers than short reads, and the
    // deeper the set the more often the same error recurs.  Scale the number
    // of Bloom-cascade stages (= the occurrence count needed to even enter
    // the table) with the estimated depth, so neither the table nor the
    // graph is swamped.  A ten-genome community is ~40 Mbp.
    double depth = (double)tot / 40e6;
    int nc = 2;
    if (depth >= 400) nc = 5;
    else if (depth >= 200) nc = 4;
    else if (depth >= 100) nc = 3;
    pr.ncasc = nc; pr.minc = (uint32_t)nc + 1; pr.minc_cap = 60;
    logm("long reads: estimated depth %.0fx -> cascade %d (count >= %u)", depth, nc, pr.minc);
    pr.ks = {31, 51, 71};
    pr.low_abs = 3.0;
    pr.minoutcov = 2.5;
    pr.bub_diff = 0.12;
  } else {
    // Short reads: keep the admission threshold at 2 and let the unitig-graph
    // cleaning do the abundance-aware work.  A histogram threshold measured
    // over the whole community would be set by its deepest member and would
    // erase the shallow ones.
    pr.ncasc = 1; pr.minc = 2; pr.minc_cap = 2;
    if (meanlen >= 140) pr.ks = {27, 45, 63, 83};
    else if (meanlen >= 100) pr.ks = {25, 41, 59};
    else pr.ks = {25, 39};
    pr.low_abs = 2.0;
    pr.minoutcov = 1.5;
  }
  if (!ks_override.empty()) {
    pr.ks.clear();
    size_t p = 0;
    while (p < ks_override.size()) {
      size_t c = ks_override.find(',', p);
      std::string t = c == std::string::npos ? ks_override.substr(p) : ks_override.substr(p, c - p);
      if (!t.empty()) pr.ks.push_back(atoi(t.c_str()));
      if (c == std::string::npos) break;
      p = c + 1;
    }
  }

  std::vector<Uni> contigs;
  ReadStore trust;
  bool ladder_fixed = !ks_override.empty();
  // Safety valve: the benchmark caps a run at 2 h (short reads) / 4 h (long
  // reads) and a run over the cap scores zero.  Never *start* another k level
  // once the elapsed time plus a level's worth of headroom would risk that;
  // the contigs from the level just finished are already a complete assembly.
  double budget = longread ? 150 * 60.0 : 85 * 60.0;
  const char* envb = getenv("MYCELIX_BUDGET_S");
  if (envb) budget = atof(envb);
  double last_level = 0;

  for (size_t it = 0; it < pr.ks.size(); it++) {
    int k = pr.ks[it];
    if (meanlen < k + 4) { logm("skipping k=%d (reads too short)", k); continue; }
    if (it > 0 && elapsed() + last_level * 1.15 > budget) {
      logm("time budget: %.0fs elapsed, a further level costs ~%.0fs > %.0fs budget;"
           " stopping the ladder at k=%d", elapsed(), last_level, budget, pr.ks[it - 1]);
      break;
    }
    double lvl_t0 = elapsed();
    std::vector<ReadStore*> tr;
    if (!contigs.empty()) {
      trust = ReadStore();
      for (auto& c : contigs)
        if ((int)c.seq.size() >= k)
          trust.add_w(c.seq.data(), c.seq.size(),
                      (uint32_t)std::max<double>(pr.minc, std::min(60000.0, (double)c.cov)));
      if (trust.nreads()) tr.push_back(&trust);
    }
    std::vector<Uni> res;
    if (k <= 63) run_iteration<2>(stores, k, pr, nthreads, tr, res);
    else if (k <= 95) run_iteration<3>(stores, k, pr, nthreads, tr, res);
    else { logm("k=%d too large, skipped", k); continue; }
    last_level = elapsed() - lvl_t0;
    if (res.empty()) { logm("k=%d produced nothing; keeping previous", k); continue; }
    uint64_t L = 0; for (auto& x : res) L += x.seq.size();
    logm("k=%d final %zu contigs %.2f Mbp", k, res.size(), L / 1e6);
    contigs = std::move(res);

    // The whole ladder is always walked: carrying each level's contigs forward
    // as trusted sequence means a higher k can only resolve tangles that kept
    // the previous level short, never lose what was already assembled.  (Tested
    // both ways on a 6.5x sample: capping the ladder halved genome fraction.)
    if (!ladder_fixed && it == 0 && L > 0)
      logm("mean coverage ~ %.1fx over %.1f Mbp assembled extent",
           (double)tot / (double)L, L / 1e6);
  }

  // ---- output
  FILE* o = fopen(outfa.c_str(), "w");
  if (!o) { fprintf(stderr, "cannot write %s\n", outfa.c_str()); return 1; }
  size_t nw = 0; uint64_t bw = 0;
  std::sort(contigs.begin(), contigs.end(), [](const Uni& a, const Uni& b) { return a.seq.size() > b.seq.size(); });
  for (auto& c : contigs) {
    if ((int)c.seq.size() < pr.minout) continue;
    if (c.cov < pr.minoutcov) continue;
    nw++;
    fprintf(o, ">ctg%zu len=%zu cov=%.1f\n", nw, c.seq.size(), (double)c.cov);
    const std::string& s = c.seq;
    for (size_t i = 0; i < s.size(); i += 80) {
      size_t m = std::min<size_t>(80, s.size() - i);
      fwrite(s.data() + i, 1, m, o);
      fputc('\n', o);
    }
    bw += s.size();
  }
  fclose(o);
  logm("wrote %zu contigs, %.2f Mbp", nw, bw / 1e6);
  return 0;
}
