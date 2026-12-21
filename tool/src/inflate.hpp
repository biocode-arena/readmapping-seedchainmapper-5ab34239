#pragma once
#include <cstdint>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

// Self-contained DEFLATE (RFC 1951) + gzip reader. No external libraries.
struct Huffman {
  int counts[16] = {};
  std::vector<int> symbols;
  void build(const std::vector<int>& lengths) {
    std::memset(counts, 0, sizeof(counts));
    for (int l : lengths) if (l > 0) counts[l]++;
    counts[0] = 0;
    int offs[16] = {};
    for (int i = 1; i < 16; i++) offs[i] = offs[i - 1] + counts[i - 1];
    symbols.assign(lengths.size(), 0);
    std::vector<int> next(16);
    for (int i = 0; i < 16; i++) next[i] = offs[i];
    for (int s = 0; s < (int)lengths.size(); s++) {
      int l = lengths[s];
      if (l > 0) symbols[next[l]++] = s;
    }
  }
};

class BitReader {
 public:
  std::ifstream in;
  std::vector<uint8_t> buf;
  size_t pos = 0, len = 0;
  uint32_t bitbuf = 0;
  int bitcnt = 0;
  bool eof = false;
  explicit BitReader(const std::string& path) : buf(65536) {
    in.open(path, std::ios::binary);
    if (!in) eof = true;
  }
  bool load() {
    if (eof) return false;
    in.read(reinterpret_cast<char*>(buf.data()), buf.size());
    std::streamsize n = in.gcount();
    if (n <= 0) { eof = true; return false; }
    pos = 0; len = (size_t)n;
    return true;
  }
  int readByteRaw() {
    if (pos >= len && !load()) return -1;
    return buf[pos++];
  }
  void fillBits() {
    while (bitcnt <= 24) {
      if (pos >= len && !load()) break;
      if (pos >= len) break;
      bitbuf |= (uint32_t)buf[pos++] << bitcnt;
      bitcnt += 8;
    }
  }
  uint32_t getBits(int n) {
    fillBits();
    uint32_t v = (n >= 32) ? bitbuf : (bitbuf & ((n == 32) ? 0xffffffffu : ((1u << n) - 1u)));
    bitbuf >>= n; bitcnt -= n;
    return v;
  }
  int getBit() { return (int)getBits(1); }
  void alignByte() {
    int drop = bitcnt % 8;
    if (drop) { bitbuf >>= drop; bitcnt -= drop; }
  }
  void skipBytes(int n) { for (int i = 0; i < n; i++) readByteRaw(); }
  void skipNullTerminated() { int c; do { c = readByteRaw(); } while (c >= 0 && c != 0); }
};

class InflateReader {
 public:
  BitReader br;
  std::vector<uint8_t> out;
  size_t outPos = 0, outLen = 0;
  uint8_t window[32768] = {};
  uint64_t totalOut = 0;
  bool done = false;
  bool atBlockStart = true;
  bool finalBlock = false;
  Huffman litHuff, distHuff;
  int pendingLen = 0, pendingDist = 0;
  explicit InflateReader(const std::string& path) : br(path), out(1 << 20) {
    parseGzipHeader();
  }
  void parseGzipHeader() {
    int m1 = br.readByteRaw(), m2 = br.readByteRaw();
    if (m1 != 0x1f || m2 != 0x8b) { done = true; return; }
    br.readByteRaw(); // method
    int flags = br.readByteRaw();
    br.skipBytes(6);
    if (flags & 0x04) { int xl = br.readByteRaw() | (br.readByteRaw() << 8); br.skipBytes(xl); }
    if (flags & 0x08) br.skipNullTerminated();
    if (flags & 0x10) br.skipNullTerminated();
    if (flags & 0x02) br.skipBytes(2);
    atBlockStart = true; finalBlock = false; done = false;
  }
  void appendByte(uint8_t b) {
    if (outLen >= out.size()) { outPos = 0; outLen = 0; }
    out[outLen++] = b;
    window[totalOut & 32767] = b;
    totalOut++;
  }
  bool fillOutput() {
    if (outPos < outLen) return true;
    if (done) return false;
    while (outPos >= outLen && !done) {
      if (pendingLen > 0) {
        uint8_t b = window[(totalOut - (uint64_t)pendingDist) & 32767];
        appendByte(b);
        pendingLen--;
        if (outPos >= outLen) break;
        continue;
      }
      if (atBlockStart) {
        int bfinal = br.getBit();
        int btype = (int)br.getBits(2);
        finalBlock = (bfinal != 0);
        if (btype == 0) {
          br.alignByte();
          int lo = br.readByteRaw(), hi = br.readByteRaw();
          int len = lo | (hi << 8);
          br.readByteRaw(); br.readByteRaw(); // NLEN
          for (int i = 0; i < len && !done; i++) {
            int c = br.readByteRaw();
            if (c < 0) { done = true; break; }
            appendByte((uint8_t)c);
            if (outPos >= outLen) break;
          }
          atBlockStart = true;
          if (finalBlock) done = true;
          continue;
        } else if (btype == 1) {
          std::vector<int> ll(288), dd(32);
          for (int i = 0; i < 144; i++) ll[i] = 8;
          for (int i = 144; i < 256; i++) ll[i] = 9;
          for (int i = 256; i < 280; i++) ll[i] = 7;
          for (int i = 280; i < 288; i++) ll[i] = 8;
          for (int i = 0; i < 32; i++) dd[i] = 5;
          litHuff.build(ll); distHuff.build(dd);
        } else if (btype == 2) {
          int hlit = (int)br.getBits(5) + 257;
          int hdist = (int)br.getBits(5) + 1;
          int hclen = (int)br.getBits(4) + 4;
          static const int order[19] = {16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15};
          std::vector<int> cl(19, 0);
          for (int i = 0; i < hclen; i++) cl[order[i]] = (int)br.getBits(3);
          Huffman clHuff; clHuff.build(cl);
          std::vector<int> lens(hlit + hdist, 0);
          int idx = 0;
          while (idx < (int)lens.size()) {
            int sym = decode(clHuff);
            if (sym < 0) { done = true; break; }
            if (sym < 16) lens[idx++] = sym;
            else if (sym == 16) {
              int prev = (idx > 0) ? lens[idx - 1] : 0;
              int rep = 3 + (int)br.getBits(2);
              for (int k = 0; k < rep && idx < (int)lens.size(); k++) lens[idx++] = prev;
            } else if (sym == 17) {
              int rep = 3 + (int)br.getBits(3);
              for (int k = 0; k < rep && idx < (int)lens.size(); k++) lens[idx++] = 0;
            } else if (sym == 18) {
              int rep = 11 + (int)br.getBits(7);
              for (int k = 0; k < rep && idx < (int)lens.size(); k++) lens[idx++] = 0;
            }
          }
          if (done) break;
          std::vector<int> ll(lens.begin(), lens.begin() + hlit);
          std::vector<int> dd(lens.begin() + hlit, lens.end());
          litHuff.build(ll); distHuff.build(dd);
        } else { done = true; break; }
        atBlockStart = false;
      }
      int sym = decode(litHuff);
      if (sym < 0) { done = true; break; }
      if (sym < 256) {
        appendByte((uint8_t)sym);
      } else if (sym == 256) {
        atBlockStart = true;
        if (finalBlock) done = true;
      } else {
        static const int lenBase[29] = {3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258};
        static const int lenExtra[29] = {0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0};
        static const int distBase[30] = {1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577};
        static const int distExtra[30] = {0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13};
        int li = sym - 257;
        if (li < 0 || li >= 29) { done = true; break; }
        int length = lenBase[li] + (int)br.getBits(lenExtra[li]);
        int dsym = decode(distHuff);
        if (dsym < 0 || dsym >= 30) { done = true; break; }
        int dist = distBase[dsym] + (int)br.getBits(distExtra[dsym]);
        pendingLen = length; pendingDist = dist;
      }
    }
    return outPos < outLen;
  }
  int decode(const Huffman& h) {
    int code = 0, first = 0, index = 0;
    for (int len = 1; len <= 15; len++) {
      code |= br.getBit();
      int cnt = h.counts[len];
      if (code - first < cnt) return h.symbols[index + (code - first)];
      index += cnt; first = (first + cnt) << 1; code <<= 1;
    }
    return -1;
  }
  bool getLine(std::string& line) {
    line.clear();
    while (true) {
      if (outPos >= outLen && !fillOutput()) return !line.empty();
      if (outPos >= outLen) return !line.empty();
      uint8_t c = out[outPos++];
      if (c == '\n') return true;
      if (c != '\r') line.push_back((char)c);
    }
  }
};
