#pragma once

#include <condition_variable>
#include <cstdint>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include "IBDmix/Genotype_Reader.h"
#include "IBDmix/IBD_Segment.h"

// Tracks IBD segments for every sample.
//
// Sites are buffered into blocks. Each full block is processed one sample at
// a time (all of the block's sites for sample 0, then sample 1, ...). With
// many samples, their combined segment state doesn't fit in the CPU cache;
// going site by site over every sample then fetches each sample's state from
// main memory at every site, while a block fetches it once per block.
//
// Blocks are processed on a background thread while the caller reads the
// next block, so reading input (e.g. from gzip through a pipe) keeps going
// during processing, as it did when each site was processed as it was read.
//
// Output is the same as processing site by site: every line a segment writes
// is tagged with its site, and lines are written in (site, sample) order.
class IBD_Collection {
 public:
  explicit IBD_Collection(double threshold, bool exclusive_end = true)
      : threshold(threshold), exclusive_end(exclusive_end) {}
  ~IBD_Collection();
  void initialize(const Genotype_Reader &reader);
  void update(const Genotype_Reader &reader, std::ostream &output);
  void purge(std::ostream &output);

  enum Recorder { counts, sites, lods };
  void add_recorder(IBD_Collection::Recorder type);
  void writeHeader(std::ostream &strm) const;

 private:
  // Sites per block: up to MAX_BLOCK_SITES, fewer when there are many
  // samples, so each block's LOD scores and bitmasks stay near
  // BLOCK_BYTES (two blocks are kept, one filling and one processing).
  static const size_t MAX_BLOCK_SITES = 1024;
  static const size_t MIN_BLOCK_SITES = 16;
  static const size_t BLOCK_BYTES = 128 << 20;
  size_t block_sites = MAX_BLOCK_SITES;

  // Sites waiting to be processed. LOD scores and bitmasks are stored
  // site-major, entry [site * num_samples + sample], so each site is copied
  // in as one contiguous row.
  struct Block {
    size_t num_sites = 0;
    std::vector<std::string> chromosomes;
    std::vector<uint64_t> positions;
    std::vector<double> lod_scores;
    std::vector<unsigned char> bitmasks;
  };

  // A streambuf that appends to a string, so we can tell when a segment
  // wrote output and where it starts and ends.
  class StringBuffer : public std::streambuf {
   public:
    std::string text;

   protected:
    int_type overflow(int_type c) override {
      if (!traits_type::eq_int_type(c, traits_type::eof()))
        text.push_back(traits_type::to_char_type(c));
      return c;
    }
    std::streamsize xsputn(const char *s, std::streamsize n) override {
      text.append(s, n);
      return n;
    }
  };

  // Output written while processing a block: text[begin, end) was written
  // at the block's site `site`.
  struct Line {
    size_t site;
    size_t begin;
    size_t end;
  };

  double threshold;
  bool exclusive_end;

  // the pool is used by IBDs, so it is declared first and destroyed last
  IBD_Pool pool;
  std::vector<IBD_Segment> IBDs;

  Block blocks[2];
  Block *filling = &blocks[0];  // block the caller is adding sites to
  Block *running = nullptr;     // block the worker is processing

  // output of the running block
  StringBuffer buffer;
  std::ostream buffered_output{&buffer};
  std::vector<Line> lines;

  // background thread coordination, guarded by mutex
  std::thread worker;
  std::mutex mutex;
  std::condition_variable work_ready;
  std::condition_variable work_done;
  bool block_ready = false;  // running block is waiting to be processed
  bool block_done = false;   // running block has been processed
  bool stopping = false;

  void process_block(const Block &block);
  void start_block(Block *block);
  void finish_block(std::ostream &output);
  void worker_loop();
};
