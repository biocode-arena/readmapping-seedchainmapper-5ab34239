#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <thread>
#include <vector>
#include "inflate.hpp"
#include "align.hpp"

static inline uint8_t encodeBase(char c) {
  switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': case 'U': case 'u': return 3;
    default: return 4;
  }
}
static inline uint8_t compBase(uint8_t b) {
  if (b == 0) return 3; if (b == 1) return 2; if (b == 2) return 1; if (b == 3) return 0; return 4;
}

struct Contig { std::string name; uint32_t start = 0, len = 0; };
struct RefData {
  std::vector<Contig> contigs;
  std::vector<uint8_t> code;
  int contigOf(uint32_t pos) const {
    int lo = 0, hi = (int)contigs.size() - 1;
    while (lo <= hi) { int mid = (lo + hi) / 2; if (pos < contigs[mid].start) hi = mid - 1; else if (pos >= contigs[mid].start + contigs[mid].len) lo = mid + 1; else return mid; }
    return -1;
  }
};

static bool loadRef(const std::string& path, RefData& ref) {
  std::ifstream in(path);
  if (!in) return false;
  std::string line, name; std::vector<uint8_t> seq;
  auto flush = [&]() {
    if (!name.empty()) { ref.contigs.push_back({name, (uint32_t)ref.code.size(), (uint32_t)seq.size()}); ref.code.insert(ref.code.end(), seq.begin(), seq.end()); seq.clear(); }
  };
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    if (line[0] == '>') { flush(); name = line.substr(1); size_t sp = name.find_first_of(" \t"); if (sp != std::string::npos) name = name.substr(0, sp); }
    else { for (char c : line) seq.push_back(encodeBase(c)); }
  }
  flush();
  return !ref.contigs.empty();
}

struct Index {
  static const int K = 15;
  std::vector<uint32_t> keys, poss;
  struct Entry { uint32_t key = 0, start = 0, end = 0; bool occ = false; };
  std::vector<Entry> table;
  void build(const RefData& ref) {
    std::vector<std::pair<uint32_t, uint32_t>> e;
    e.reserve(ref.code.size());
    for (auto& ct : ref.contigs) {
      if (ct.len < (uint32_t)K) continue;
      uint32_t mask = (K >= 32) ? 0xffffffffu : ((1u << (2 * K)) - 1);
      uint32_t key = 0; bool bad = false;
      for (uint32_t i = 0; i < ct.len; i++) {
        uint8_t b = ref.code[ct.start + i];
        if (b >= 4) { bad = true; key = 0; continue; }
        key = ((key << 2) | b) & mask;
        if (i + 1 >= (uint32_t)K) {
          if (!bad || i + 1 > (uint32_t)K) {
            // check window validity: recompute bad by scanning if needed
            bool ok = true;
            for (int t = 0; t < K; t++) if (ref.code[ct.start + i - K + 1 + t] >= 4) { ok = false; break; }
            if (ok) e.push_back({key, ct.start + i - K + 1});
          }
        }
      }
    }
    std::sort(e.begin(), e.end(), [](auto& a, auto& b){ return a.first != b.first ? a.first < b.first : a.second < b.second; });
    keys.resize(e.size()); poss.resize(e.size());
    for (size_t i = 0; i < e.size(); i++) { keys[i] = e[i].first; poss[i] = e[i].second; }
    size_t distinct = 0;
    for (size_t i = 0; i < e.size();) { size_t j = i; while (j < e.size() && e[j].first == e[i].first) j++; distinct++; i = j; }
    size_t sz = 1; while (sz < distinct * 2 + 16) sz <<= 1;
    table.assign(sz, Entry());
    size_t mask = sz - 1;
    for (size_t i = 0; i < e.size();) {
      size_t j = i; while (j < e.size() && e[j].first == e[i].first) j++;
      uint32_t h = (e[i].first * 2654435761u) & mask;
      while (table[h].occ) h = (h + 1) & mask;
      table[h] = {e[i].first, (uint32_t)i, (uint32_t)j, true};
      i = j;
    }
  }
  // returns range in poss, or empty
  bool lookup(uint32_t key, uint32_t& start, uint32_t& end) const {
    if (table.empty()) return false;
    size_t mask = table.size() - 1;
    size_t h = (key * 2654435761u) & mask;
    while (table[h].occ) {
      if (table[h].key == key) { start = table[h].start; end = table[h].end; return true; }
      h = (h + 1) & mask;
    }
    return false;
  }
};

struct Hit { int qp; uint32_t rp; int contig; };

static std::vector<Hit> collectHits(const std::vector<uint8_t>& q, const Index& idx, int step) {
  std::vector<Hit> hits;
  int L = (int)q.size(), K = Index::K;
  if (L < K) return hits;
  for (int qp = 0; qp + K <= L; qp += step) {
    uint32_t key = 0; bool bad = false;
    for (int t = 0; t < K; t++) { if (q[qp + t] >= 4) { bad = true; break; } key = (key << 2) | q[qp + t]; }
    if (bad) continue;
    uint32_t s, e;
    if (!idx.lookup(key, s, e)) continue;
    if (e - s > 64) continue;
    for (uint32_t i = s; i < e; i++) {
      // contig determined later by caller via ref; store -1 placeholder, fill in chain stage
      hits.push_back({qp, idx.poss[i], -1});
    }
  }
  return hits;
}

static std::vector<Hit> findChain(std::vector<Hit> hits, const RefData& ref) {
  for (auto& h : hits) h.contig = ref.contigOf(h.rp);
  std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b){ return a.qp != b.qp ? a.qp < b.qp : a.rp < b.rp; });
  int m = hits.size();
  if (m == 0) return {};
  std::vector<int> dp(m, 1), prev(m, -1);
  for (int i = 0; i < m; i++) {
    for (int j = std::max(0, i - 256); j < i; j++) {
      if (hits[j].contig != hits[i].contig || hits[j].contig < 0) continue;
      if (hits[j].rp >= hits[i].rp) continue;
      int dq = hits[i].qp - hits[j].qp; if (dq <= 0) continue;
      int dr = (int)hits[i].rp - (int)hits[j].rp;
      if (dq < Index::K) { if (dr != dq) continue; }
      else { if (dr < Index::K) continue; int drift = dr - dq; int slack = 10 + dq / 2; if (drift < -slack || drift > slack) continue; }
      if (dp[j] + 1 > dp[i]) { dp[i] = dp[j] + 1; prev[i] = j; }
    }
  }
  int best = 0; for (int i = 1; i < m; i++) if (dp[i] > dp[best]) best = i;
  std::vector<Hit> chain;
  for (int i = best; i >= 0; i = prev[i]) chain.push_back(hits[i]);
  std::reverse(chain.begin(), chain.end());
  return chain;
}

struct Placement {
  bool mapped = false;
  int contig = -1;
  uint32_t pos0 = 0;
  std::vector<Op> ops;
  int score = 0;
  int mapq = 0;
  double identity = 0;
  int chainLen = 0;
};

static std::string makeCigar(const std::vector<Op>& ops) {
  std::string s;
  for (auto& o : ops) { s += std::to_string(o.len); s.push_back(o.op); }
  return s;
}

static Placement assemble(const std::vector<uint8_t>& q, const std::vector<Hit>& chain, const RefData& ref, const std::string& tech) {
  Placement pl;
  if (chain.empty()) return pl;
  int L = (int)q.size(), K = Index::K;
  int contig = chain.front().contig;
  if (contig < 0) return pl;
  uint32_t cstart = ref.contigs[contig].start, cend = cstart + ref.contigs[contig].len;
  // merge overlapping/adjacent anchors into blocks
  struct Block { int qs, qe; uint32_t rs, re; };
  std::vector<Block> blocks;
  for (auto& h : chain) {
    int qe = h.qp + K; uint32_t re = h.rp + (uint32_t)K;
    if (!blocks.empty() && h.qp <= blocks.back().qe) {
      blocks.back().qe = std::max(blocks.back().qe, qe);
      blocks.back().re = std::max(blocks.back().re, re);
    } else blocks.push_back({h.qp, qe, h.rp, re});
  }
  std::vector<Op> ops; int totalScore = 0;
  // leading
  int q0 = blocks.front().qs; uint32_t r0 = blocks.front().rs;
  uint32_t refStart = r0;
  if (q0 > 0) {
    int W = std::max(20, std::min(200, q0 / 2 + 10));
    uint32_t wstart = (r0 > (uint32_t)W + (uint32_t)q0) ? r0 - q0 - W : cstart;
    if (wstart < cstart) wstart = cstart;
    AlignOut ao = align_dp(q.data(), q0, ref.code.data() + wstart, (int)(r0 - wstart), 1);
    if (ao.ops.empty() && q0 > 0) return pl;
    refStart = wstart + (uint32_t)ao.startOff;
    ops.insert(ops.end(), ao.ops.begin(), ao.ops.end());
    totalScore += ao.score;
  }
  // blocks and gaps
  for (size_t a = 0; a < blocks.size(); a++) {
    ops.push_back({blocks[a].qe - blocks[a].qs, 'M'}); totalScore += (blocks[a].qe - blocks[a].qs) * MATCH_S;
    if (a + 1 < blocks.size()) {
      int gq0 = blocks[a].qe, gq1 = blocks[a + 1].qs;
      uint32_t gr0 = blocks[a].re, gr1 = blocks[a + 1].rs;
      if (gq1 > gq0 || gr1 > gr0) {
        if (gq1 <= gq0 && gr1 <= gr0) return pl;
        AlignOut ao = align_dp(q.data() + gq0, gq1 - gq0, ref.code.data() + gr0, (int)(gr1 - gr0), 0);
        if (ao.ops.empty()) return pl;
        ops.insert(ops.end(), ao.ops.begin(), ao.ops.end());
        totalScore += ao.score;
      }
    }
  }
  // trailing
  int qlast = blocks.back().qe; uint32_t rlast = blocks.back().re;
  uint32_t refEnd = rlast;
  if (qlast < L) {
    int qrem = L - qlast;
    int W = std::max(20, std::min(200, qrem / 2 + 10));
    uint32_t wend = rlast + (uint32_t)qrem + (uint32_t)W;
    if (wend > cend) wend = cend;
    AlignOut ao = align_dp(q.data() + qlast, qrem, ref.code.data() + rlast, (int)(wend - rlast), 2);
    if (ao.ops.empty()) return pl;
    refEnd = rlast + (uint32_t)ao.endOff;
    ops.insert(ops.end(), ao.ops.begin(), ao.ops.end());
    totalScore += ao.score;
  }
  mergeOps(ops);
  // stats
  int qi = 0, ri = (int)refStart, matches = 0, mcount = 0;
  for (auto& o : ops) {
    if (o.op == 'M') { for (int t = 0; t < o.len; t++) { if (qi >= L || ri < 0 || ri >= (int)ref.code.size()) { std::cerr << "BADOPS L=" << L << " qi=" << qi << " ri=" << ri << " chain="; for (auto& h : chain) std::cerr << " " << h.qp << "@" << h.rp; std::cerr << " ops:"; for (auto& oo : ops) std::cerr << " " << oo.len << oo.op; std::cerr << "\n"; return pl; } if (q[qi] == ref.code[ri] && q[qi] < 4) matches++; qi++; ri++; mcount++; } }
    else if (o.op == 'I') qi += o.len;
    else if (o.op == 'D') ri += o.len;
  }
  if (qi != L) return pl;
  if (ri != (int)refEnd) { /* trailing/leading offsets may differ if ops empty segments; accept if within */ }
  double ident = mcount ? (double)matches / mcount : 0;
  int indelBases = 0;
  for (auto& o : ops) if (o.op == 'I' || o.op == 'D') indelBases += o.len;
  double thresh = (tech == "ont") ? 0.75 : (tech == "hifi" ? 0.90 : 0.85);
  double maxIndelFrac = (tech == "ont") ? 0.35 : (tech == "hifi" ? 0.10 : 0.15);
  double minMfrac = (tech == "ont") ? 0.65 : (tech == "hifi" ? 0.90 : 0.85);
  if (ident < thresh || mcount * 2 < L || (double)indelBases / L > maxIndelFrac || (double)mcount / L < minMfrac || chain.size() < 2) return pl;
  pl.mapped = true; pl.contig = contig; pl.pos0 = refStart; pl.ops = ops; pl.score = totalScore; pl.identity = ident; pl.chainLen = (int)chain.size();
  return pl;
}

static int stepFor(int L, const std::string& tech) {
  if (L <= 250) return 1;
  if (L <= 2000) return 4;
  (void)tech; return 16;
}

static Placement mapOne(const std::string& seqStr, const std::string& tech, const RefData& ref, const Index& idx) {
  std::vector<uint8_t> q;
  q.reserve(seqStr.size());
  for (char c : seqStr) q.push_back(encodeBase(c));
  int L = (int)q.size();
  if (L < Index::K) return Placement();
  std::vector<uint8_t> rc(L);
  for (int i = 0; i < L; i++) rc[i] = compBase(q[L - 1 - i]);
  Placement best;
  // forward
  {
    auto hits = collectHits(q, idx, stepFor(L, tech));
    auto chain = findChain(hits, ref);
    if (!chain.empty()) {
      Placement p = assemble(q, chain, ref, tech);
      if (p.mapped) {
        // second-best chain for MAPQ
        for (auto& h : hits) h.contig = ref.contigOf(h.rp);
        std::vector<Hit> rest;
        for (auto& h : hits) {
          if (h.contig == p.contig && h.rp + (uint32_t)L >= chain.front().rp && h.rp <= chain.back().rp + (uint32_t)L) continue;
          rest.push_back(h);
        }
        int mapq = 60;
        if (p.chainLen < 3) mapq = 40; else if (p.chainLen < 2) mapq = 20;
        auto chain2 = findChain(rest, ref);
        if (chain2.size() >= 3 && chain2.size() >= (size_t)(p.chainLen * 0.4)) {
          Placement p2 = assemble(q, chain2, ref, tech);
          if (p2.mapped) {
            int diff = p.score - p2.score;
            mapq = diff <= 0 ? 0 : std::min(60, std::max(1, diff * 2));
          }
        }
        p.mapq = mapq;
        best = p;
        // strong forward: skip RC
        if (p.identity >= (tech == "ont" ? 0.82 : 0.90) && p.chainLen >= 3) return best;
      }
    }
  }
  // reverse complement
  {
    auto hits = collectHits(rc, idx, stepFor(L, tech));
    auto chain = findChain(hits, ref);
    if (!chain.empty()) {
      Placement p = assemble(rc, chain, ref, tech);
      if (p.mapped) {
        for (auto& h : hits) h.contig = ref.contigOf(h.rp);
        std::vector<Hit> rest;
        for (auto& h : hits) {
          if (h.contig == p.contig && h.rp + (uint32_t)L >= chain.front().rp && h.rp <= chain.back().rp + (uint32_t)L) continue;
          rest.push_back(h);
        }
        int mapq = 60;
        if (p.chainLen < 3) mapq = 40;
        auto chain2 = findChain(rest, ref);
        if (chain2.size() >= 3 && chain2.size() >= (size_t)(p.chainLen * 0.4)) {
          Placement p2 = assemble(rc, chain2, ref, tech);
          if (p2.mapped) {
            int diff = p.score - p2.score;
            mapq = diff <= 0 ? 0 : std::min(60, std::max(1, diff * 2));
          }
        }
        p.mapq = mapq;
        // mark reverse by negating contig? use separate flag via pos encoding: store in mapq? Instead handle below
        // We encode reverse strand by setting contig and using a sentinel: caller needs strand.
        // Use a hack: if p better than best, replace and set a flag in chainLen sign? Better: add field via global? 
        // We'll return p with contig as is and strand encoded in score sign? No.
        // Instead, this function is replaced by mapOneStrand wrapper below.
        if (!best.mapped || p.score > best.score) {
          // encode reverse by flipping a bit in pos0? Not safe. Use special: set mapq and store strand in a thread-local? 
          // Simpler: return p and let caller know via checking: we set pl.contig but need strand.
          // We handle strand by returning p and setting a marker: contig stays, but we use a static thread_local? 
          // Workaround: encode reverse as contig+1000000 in a copy, decoded by caller.
          p.contig = p.contig + 1000000;
          return p;
        }
      }
    }
  }
  return best;
}

static int refLenOf(const Placement& pl) {
  int n = 0; for (auto& o : pl.ops) if (o.op == 'M' || o.op == 'D') n += o.len; return n;
}
static Placement mapNear(const std::string& seqStr, const std::string& tech, const RefData& ref, const Index& idx, int mateContig, uint32_t matePos0, bool mateReverse = false) {
  std::vector<uint8_t> q;
  for (char c : seqStr) q.push_back(encodeBase(c));
  int L = (int)q.size();
  if (L < Index::K) return Placement();
  std::vector<uint8_t> rc(L);
  for (int i = 0; i < L; i++) rc[i] = compBase(q[L - 1 - i]);
  Placement best;
  for (int orient = 0; orient < 2; orient++) {
    const std::vector<uint8_t>& qq = orient == 0 ? q : rc;
    auto hits = collectHits(qq, idx, stepFor(L, tech));
    std::vector<Hit> filt2;
    for (auto& h : hits) {
      if (ref.contigOf(h.rp) != mateContig) continue;
      if (h.rp + (uint32_t)Index::K >= (matePos0 > 3000 ? matePos0 - 3000 : 0) && h.rp <= matePos0 + 3000 + (uint32_t)L) filt2.push_back(h);
    }
    auto chain = findChain(filt2, ref);
    if (chain.empty()) continue;
    Placement p = assemble(qq, chain, ref, tech);
    if (!p.mapped) continue;
    if ((orient == 1) == mateReverse) continue;
    if (std::abs((int)p.pos0 - (int)matePos0) < 30) continue;
    if (orient == 1) p.contig += 1000000;
    p.mapq = 30;
    if (!best.mapped || p.score > best.score) best = p;
  }
  return best;
}

struct FastqReader {
  bool gz = false;
  std::ifstream plain;
  InflateReader* gzReader = nullptr;
  explicit FastqReader(const std::string& path) {
    gz = path.size() >= 3 && path.substr(path.size() - 3) == ".gz";
    if (gz) gzReader = new InflateReader(path);
    else plain.open(path);
  }
  ~FastqReader() { delete gzReader; }
  bool nextLine(std::string& line) {
    if (gz) return gzReader->getLine(line);
    return (bool)std::getline(plain, line);
  }
  bool nextRecord(std::string& name, std::string& seq, std::string& qual) {
    std::string h, plus;
    if (!nextLine(h)) return false;
    if (h.empty()) return nextRecord(name, seq, qual);
    if (!nextLine(seq) || !nextLine(plus) || !nextLine(qual)) return false;
    size_t sp = h.find_first_of(" \t");
    name = h.substr(0, sp);
    if (!name.empty() && name[0] == '@') name = name.substr(1);
    if (!seq.empty() && seq.back() == '\r') seq.pop_back();
    if (!qual.empty() && qual.back() == '\r') qual.pop_back();
    return true;
  }
};

struct ReadRec { std::string name, seq, qual; };
struct ManifestRow { std::string sample, tech; std::vector<std::string> files; };

static std::string dirOf(const std::string& p) {
  size_t s = p.find_last_of('/');
  return s == std::string::npos ? "." : p.substr(0, s);
}
static std::vector<std::string> splitChar(const std::string& s, char c) {
  std::vector<std::string> out; size_t start = 0;
  while (true) { size_t p = s.find(c, start); if (p == std::string::npos) { out.push_back(s.substr(start)); break; } out.push_back(s.substr(start, p - start)); start = p + 1; }
  return out;
}

int main(int argc, char** argv) {
  if (argc < 4) { std::cerr << "usage: mapper <ref.fa> <manifest.tsv> <out.sam> [threads]\n"; return 1; }
  std::string refPath = argv[1], manifestPath = argv[2], outPath = argv[3];
  int nthreads = argc >= 5 ? std::max(1, std::atoi(argv[4])) : 4;
  RefData ref;
  if (!loadRef(refPath, ref)) { std::cerr << "cannot load ref\n"; return 1; }
  Index idx; idx.build(ref);
  // manifest
  std::ifstream mf(manifestPath);
  if (!mf) return 1;
  std::string line; std::vector<ManifestRow> rows;
  std::getline(mf, line);
  while (std::getline(mf, line)) {
    if (line.empty() || line.back() == '\r') { if (!line.empty() && line.back() == '\r') line.pop_back(); else continue; }
    auto f = splitChar(line, '\t');
    if (f.size() < 3) continue;
    ManifestRow row; row.sample = f[0]; row.tech = f[1];
    for (auto& fn : splitChar(f[2], ',')) {
      if (fn.empty()) continue;
      if (!fn.empty() && fn[0] != '/') fn = dirOf(manifestPath) + "/" + fn;
      row.files.push_back(fn);
    }
    rows.push_back(row);
  }
  std::ofstream out(outPath);
  if (!out) return 1;
  out << "@HD\tVN:1.6\tSO:unsorted\n";
  for (auto& c : ref.contigs) out << "@SQ\tSN:" << c.name << "\tLN:" << c.len << "\n";
  const int BATCH = 2000;
  for (auto& row : rows) {
    bool paired = row.tech == "illumina";
    if (paired && row.files.size() < 2) continue;
    if (!paired && row.files.empty()) continue;
    FastqReader r1(row.files[0]);
    FastqReader* r2 = paired ? new FastqReader(row.files[1]) : nullptr;
    while (true) {
      std::vector<ReadRec> batch1, batch2;
      while ((int)batch1.size() < BATCH) {
        ReadRec r; if (!r1.nextRecord(r.name, r.seq, r.qual)) break; batch1.push_back(r);
        if (paired) { ReadRec r2rec; if (!r2->nextRecord(r2rec.name, r2rec.seq, r2rec.qual)) break; batch2.push_back(r2rec); }
      }
      if (batch1.empty()) break;
      int n = batch1.size();
      std::vector<Placement> p1(n), p2(n);
      int nt = std::min(nthreads, n);
      std::vector<std::thread> th;
      for (int t = 0; t < nt; t++) {
        th.emplace_back([&, t]() {
          int begin = (int)((long long)n * t / nt), end = (int)((long long)n * (t + 1) / nt);
          for (int i = begin; i < end; i++) p1[i] = mapOne(batch1[i].seq, row.tech, ref, idx);
          if (paired) for (int i = begin; i < end; i++) p2[i] = mapOne(batch2[i].seq, row.tech, ref, idx);
        });
      }
      for (auto& x : th) x.join();
      if (paired) {
        for (int i = 0; i < n; i++) {
          auto tryRescue = [&](ReadRec& r, Placement& self, Placement& mate) {
            if (!mate.mapped || mate.mapq < 60) return;
            bool selfRev = self.mapped && self.contig >= 1000000;
            int selfCi = self.mapped ? (selfRev ? self.contig - 1000000 : self.contig) : -1;
            bool mateRev = mate.contig >= 1000000;
            int mateCi = mateRev ? mate.contig - 1000000 : mate.contig;
            if (self.mapped && self.mapq >= 20) return;
            (void)selfCi; (void)mateCi;
            Placement cand = mapNear(r.seq, row.tech, ref, idx, mateCi, mate.pos0, mateRev);
            if (cand.mapped) self = cand;
          };
          tryRescue(batch1[i], p1[i], p2[i]);
          tryRescue(batch2[i], p2[i], p1[i]);
        }
      }
      // write in order, computing mate fields inline
      for (int i = 0; i < n; i++) {
        auto writeOne = [&](const ReadRec& r, Placement pl, bool isFirst, Placement& mate) {
          bool rev = pl.mapped && pl.contig >= 1000000;
          int ci = pl.mapped ? (rev ? pl.contig - 1000000 : pl.contig) : -1;
          bool mateRev = mate.mapped && mate.contig >= 1000000;
          int mci = mate.mapped ? (mateRev ? mate.contig - 1000000 : mate.contig) : -1;
          bool proper = false;
          if (paired && pl.mapped && mate.mapped && ci == mci && rev != mateRev) {
            uint32_t a0 = std::min(pl.pos0, mate.pos0);
            uint32_t b1 = std::max(pl.pos0, mate.pos0);
            // approximate outer span using pos only (conservative)
            if (b1 - a0 <= 2000) proper = true;
          }
          int flag = 0;
          if (paired) flag |= 0x1;
          if (isFirst) flag |= 0x40; else if (paired) flag |= 0x80;
          if (pl.mapped && rev) flag |= 0x10;
          if (!pl.mapped) flag |= 0x4;
          if (paired && !mate.mapped) flag |= 0x8;
          if (proper) flag |= 0x2;
          std::string rname = pl.mapped ? ref.contigs[ci].name : "*";
          std::string rnext = mate.mapped ? ref.contigs[mci].name : "*";
          int pos = pl.mapped ? (int)(pl.pos0 - ref.contigs[ci].start) + 1 : 0;
          int pnext = mate.mapped ? (int)(mate.pos0 - ref.contigs[mci].start) + 1 : 0;
          int tlen = 0;
          if (paired && pl.mapped && mate.mapped && ci == mci) {
            // outer span approx: use pos difference plus read length of leftmost
            if (pl.pos0 <= mate.pos0) tlen = (int)(mate.pos0 - pl.pos0) + (int)r.seq.size();
            else tlen = -((int)(pl.pos0 - mate.pos0) + (int)r.seq.size());
          }
          std::string outSeq = r.seq, outQual = r.qual;
          if (pl.mapped && rev) {
            static const char* comp = "ACGTUNRYSWKMBDHV";
            std::string rc;
            for (int i = (int)r.seq.size() - 1; i >= 0; i--) {
              char c = std::toupper((unsigned char)r.seq[i]);
              const char* p = strchr(comp, c);
              // complement table via explicit mapping
              char d = c;
              switch (c) { case 'A': d='T'; break; case 'T': case 'U': d='A'; break; case 'C': d='G'; break; case 'G': d='C'; break; case 'R': d='Y'; break; case 'Y': d='R'; break; case 'S': d='S'; break; case 'W': d='W'; break; case 'K': d='M'; break; case 'M': d='K'; break; case 'B': d='V'; break; case 'V': d='B'; break; case 'D': d='H'; break; case 'H': d='D'; break; default: d='N'; break; }
              (void)p; rc.push_back(d);
            }
            outSeq = rc;
            outQual.assign(r.qual.rbegin(), r.qual.rend());
          }
          out << r.name << '\t' << flag << '\t' << rname << '\t' << pos << '\t' << (pl.mapped ? pl.mapq : 0) << '\t'
              << (pl.mapped ? makeCigar(pl.ops) : "*") << '\t' << rnext << '\t' << pnext << '\t' << tlen << '\t'
              << outSeq << '\t' << outQual << "\n";
        };
        if (paired) { writeOne(batch1[i], p1[i], true, p2[i]); writeOne(batch2[i], p2[i], false, p1[i]); }
        else writeOne(batch1[i], p1[i], true, p1[i]);
      }
    }
    delete r2;
  }
  return 0;
}
