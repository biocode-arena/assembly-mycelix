// Minimal self-contained gzip/DEFLATE decompressor (RFC 1951/1952).
// No zlib dependency.  Streaming, resumable at symbol granularity.
#pragma once
#include <cstdint>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <fcntl.h>
#include <unistd.h>

namespace mz {

struct Huff {
  uint16_t count[16];
  uint16_t symbol[320];
  int32_t  fast[1 << 9];
};

static void huff_build(Huff& h, const uint8_t* lens, int n) {
  memset(h.count, 0, sizeof(h.count));
  for (int i = 0; i < n; i++) h.count[lens[i]]++;
  h.count[0] = 0;
  uint16_t offs[17];
  offs[1] = 0;
  for (int l = 1; l < 16; l++) offs[l + 1] = (uint16_t)(offs[l] + h.count[l]);
  for (int i = 0; i < n; i++)
    if (lens[i]) h.symbol[offs[lens[i]]++] = (uint16_t)i;
  for (int i = 0; i < (1 << 9); i++) h.fast[i] = -1;
  uint32_t nextcode[16];
  uint32_t code = 0;
  for (int l = 1; l <= 15; l++) {
    code = (code + h.count[l - 1]) << 1;
    nextcode[l] = code;
  }
  for (int i = 0; i < n; i++) {
    int L = lens[i];
    if (!L) continue;
    uint32_t c = nextcode[L]++;
    if (L <= 9) {
      uint32_t r = 0;
      for (int b = 0; b < L; b++)
        if (c & (1u << b)) r |= 1u << (L - 1 - b);
      for (uint32_t j = r; j < (1u << 9); j += (1u << L))
        h.fast[j] = (int32_t)((L << 16) | i);
    }
  }
}

static const uint16_t LBASE[29] = {3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258};
static const uint8_t  LEXT[29]  = {0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0};
static const uint16_t DBASE[30] = {1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577};
static const uint8_t  DEXT[30]  = {0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13};

enum { ST_MEMBER, ST_BLOCK, ST_INBLOCK, ST_DONE };

struct Gz {
  int fd = -1;
  bool raw = false;      // not gzip: pass through
  std::vector<uint8_t> ib;
  size_t ip = 0, inn = 0;
  bool ieof = false;
  uint64_t bb = 0;
  int nb = 0;
  std::vector<uint8_t> ob;
  size_t wpos = 0, limit = 0;
  static const size_t HIST = 32768;
  static const size_t CHUNK = 1u << 21;
  int state = ST_MEMBER;
  bool last = false;
  int btype = 0;
  size_t stored_left = 0;
  Huff lenc, dstc;
  bool first_out = true;
  bool bad = false;

  bool open(const char* path) {
    fd = ::open(path, O_RDONLY);
    if (fd < 0) return false;
    ib.resize(1u << 20);
    ob.resize(HIST + CHUNK + 512);
    limit = HIST + CHUNK;
    fill_in();
    if (inn >= 2 && ib[0] == 0x1f && ib[1] == 0x8b) raw = false;
    else raw = true;
    return true;
  }
  void close() { if (fd >= 0) { ::close(fd); fd = -1; } }

  void fill_in() {
    if (ip > 0 && ip == inn) { ip = inn = 0; }
    if (inn == ib.size()) return;
    ssize_t r = ::read(fd, ib.data() + inn, ib.size() - inn);
    if (r <= 0) { ieof = true; return; }
    inn += (size_t)r;
  }

  int real_bits = 0;
  inline void refill() {
    while (nb <= 56) {
      if (ip >= inn) {
        if (ieof) { nb += 8; continue; }  // zero padding
        if (ip == inn) { ip = inn = 0; }
        fill_in();
        if (ip >= inn) { nb += 8; continue; }
      }
      bb |= (uint64_t)ib[ip++] << nb;
      nb += 8;
      real_bits += 8;
    }
  }
  inline uint32_t getbits(int n) {
    if (nb < n) refill();
    uint32_t v = (uint32_t)(bb & ((n == 32) ? 0xFFFFFFFFu : ((1u << n) - 1)));
    bb >>= n; nb -= n;
    real_bits -= n; if (real_bits < 0) real_bits = 0;
    return v;
  }
  inline void align_byte() { int r = nb & 7; bb >>= r; nb -= r; real_bits -= r; if (real_bits < 0) real_bits = 0; }

  inline int decode(const Huff& h) {
    if (nb < 16) refill();
    uint32_t v = (uint32_t)(bb & 511u);
    int32_t e = h.fast[v];
    if (e >= 0) { int L = e >> 16; bb >>= L; nb -= L; real_bits -= L; if (real_bits < 0) real_bits = 0; return e & 0xFFFF; }
    int code = 0, first = 0, index = 0;
    for (int l = 1; l <= 15; l++) {
      code |= (int)(bb & 1); bb >>= 1; nb--; if (real_bits > 0) real_bits--;
      int cnt = h.count[l];
      if (code - first < cnt) return h.symbol[index + (code - first)];
      index += cnt; first = (first + cnt) << 1; code <<= 1;
      if (nb < 1) refill();
    }
    return -1;
  }

  bool member_header() {
    align_byte();
    // need two magic bytes
    if (nb < 16) refill();
    if (real_bits < 16) return false;
    uint32_t m0 = getbits(8), m1 = getbits(8);
    if (m0 != 0x1f || m1 != 0x8b) return false;
    getbits(8);                 // CM
    uint32_t flg = getbits(8);
    for (int i = 0; i < 6; i++) getbits(8);
    if (flg & 4) { uint32_t xl = getbits(8); xl |= getbits(8) << 8; for (uint32_t i = 0; i < xl; i++) getbits(8); }
    if (flg & 8) { while (getbits(8) != 0) {} }
    if (flg & 16) { while (getbits(8) != 0) {} }
    if (flg & 2) { getbits(8); getbits(8); }
    return true;
  }

  void block_header() {
    last = getbits(1) != 0;
    btype = (int)getbits(2);
    if (btype == 0) {
      align_byte();
      uint32_t l = getbits(8); l |= getbits(8) << 8;
      getbits(8); getbits(8);
      stored_left = l;
    } else if (btype == 1) {
      uint8_t ll[288], dl[30];
      for (int i = 0; i < 144; i++) ll[i] = 8;
      for (int i = 144; i < 256; i++) ll[i] = 9;
      for (int i = 256; i < 280; i++) ll[i] = 7;
      for (int i = 280; i < 288; i++) ll[i] = 8;
      for (int i = 0; i < 30; i++) dl[i] = 5;
      huff_build(lenc, ll, 288);
      huff_build(dstc, dl, 30);
    } else if (btype == 2) {
      static const uint8_t ord[19] = {16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15};
      int nlen = (int)getbits(5) + 257;
      int ndist = (int)getbits(5) + 1;
      int ncode = (int)getbits(4) + 4;
      uint8_t cl[19]; memset(cl, 0, sizeof(cl));
      for (int i = 0; i < ncode; i++) cl[ord[i]] = (uint8_t)getbits(3);
      Huff ch; huff_build(ch, cl, 19);
      uint8_t lens[288 + 32]; memset(lens, 0, sizeof(lens));
      int i = 0;
      while (i < nlen + ndist) {
        int s = decode(ch);
        if (s < 0) { bad = true; state = ST_DONE; return; }
        if (s < 16) lens[i++] = (uint8_t)s;
        else if (s == 16) {
          if (i == 0) { bad = true; state = ST_DONE; return; }
          uint8_t p = lens[i - 1];
          int r = 3 + (int)getbits(2);
          while (r-- && i < nlen + ndist) lens[i++] = p;
        } else if (s == 17) {
          int r = 3 + (int)getbits(3);
          while (r-- && i < nlen + ndist) lens[i++] = 0;
        } else {
          int r = 11 + (int)getbits(7);
          while (r-- && i < nlen + ndist) lens[i++] = 0;
        }
      }
      huff_build(lenc, lens, nlen);
      huff_build(dstc, lens + nlen, ndist);
    } else { bad = true; state = ST_DONE; return; }
    state = ST_INBLOCK;
  }

  void end_of_block() {
    if (last) {
      align_byte();
      for (int i = 0; i < 8; i++) getbits(8);
      state = ST_MEMBER;
    } else state = ST_BLOCK;
  }

  void inflate_part() {
    if (btype == 0) {
      size_t n = limit - wpos;
      if (n > stored_left) n = stored_left;
      for (size_t i = 0; i < n; i++) ob[wpos++] = (uint8_t)getbits(8);
      stored_left -= n;
      if (stored_left == 0) end_of_block();
      return;
    }
    uint8_t* o = ob.data();
    while (wpos < limit) {
      int sym = decode(lenc);
      if (sym < 0) { bad = true; state = ST_DONE; return; }
      if (sym < 256) { o[wpos++] = (uint8_t)sym; continue; }
      if (sym == 256) { end_of_block(); return; }
      sym -= 257;
      if (sym >= 29) { bad = true; state = ST_DONE; return; }
      int len = LBASE[sym] + (int)getbits(LEXT[sym]);
      int ds = decode(dstc);
      if (ds < 0 || ds >= 30) { bad = true; state = ST_DONE; return; }
      size_t dist = DBASE[ds] + (size_t)getbits(DEXT[ds]);
      if (dist > wpos) { bad = true; state = ST_DONE; return; }
      uint8_t* d = o + wpos;
      const uint8_t* s = d - dist;
      for (int i = 0; i < len; i++) d[i] = s[i];
      wpos += (size_t)len;
    }
  }

  // Returns a pointer to freshly decompressed bytes; n==0 means EOF.
  bool next(const uint8_t*& p, size_t& n) {
    if (raw) {
      if (first_out) { first_out = false; }
      // serve from input buffer directly
      if (ip >= inn) {
        ip = inn = 0;
        if (ieof) { n = 0; return false; }
        fill_in();
        if (ip >= inn) { n = 0; return false; }
      }
      p = ib.data() + ip; n = inn - ip; ip = inn;
      return true;
    }
    if (wpos > HIST) {
      memmove(ob.data(), ob.data() + wpos - HIST, HIST);
      wpos = HIST;
    }
    size_t start = wpos;
    while (wpos < limit && state != ST_DONE) {
      if (state == ST_MEMBER) {
        if (!member_header()) { state = ST_DONE; break; }
        state = ST_BLOCK;
      } else if (state == ST_BLOCK) {
        block_header();
      } else {
        inflate_part();
      }
    }
    n = wpos - start;
    p = ob.data() + start;
    return n > 0;
  }
};

}  // namespace mz
