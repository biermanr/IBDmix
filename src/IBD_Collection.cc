#include "IBDmix/IBD_Collection.h"

#include <algorithm>

// definitions for the constants, needed in C++11 because std::min and
// std::max take them by reference
const size_t IBD_Collection::MAX_BLOCK_SITES;
const size_t IBD_Collection::MIN_BLOCK_SITES;
const size_t IBD_Collection::BLOCK_BYTES;

IBD_Collection::~IBD_Collection() {
  {
    std::lock_guard<std::mutex> lock(mutex);
    stopping = true;
  }
  work_ready.notify_all();
  if (worker.joinable()) worker.join();
}

void IBD_Collection::initialize(const Genotype_Reader &reader) {
  const std::vector<std::string> &samples = reader.get_samples();
  size_t num_samples = samples.size();

  IBDs.reserve(num_samples);
  for (auto &sample : samples)
    IBDs.emplace_back(sample, threshold, &pool, exclusive_end);

  size_t bytes_per_site =
      std::max<size_t>(num_samples, 1) * (sizeof(double) + sizeof(char));
  block_sites = std::max(MIN_BLOCK_SITES,
                         std::min(MAX_BLOCK_SITES, BLOCK_BYTES / bytes_per_site));
  for (auto &block : blocks) {
    block.chromosomes.resize(block_sites);
    block.positions.resize(block_sites);
    block.lod_scores.resize(num_samples * block_sites);
    block.bitmasks.resize(num_samples * block_sites);
  }

  worker = std::thread(&IBD_Collection::worker_loop, this);
}

void IBD_Collection::update(const Genotype_Reader &reader,
                            std::ostream &output) {
  size_t site = filling->num_sites;
  size_t num_samples = IBDs.size();
  filling->chromosomes[site] = reader.getChromosome();
  filling->positions[site] = reader.getPosition();
  unsigned char line_filter = reader.getLineFilter();
  double *lod_scores = &filling->lod_scores[site * num_samples];
  unsigned char *bitmasks = &filling->bitmasks[site * num_samples];
  for (size_t i = 0; i < num_samples; ++i) {
    lod_scores[i] = reader.getLodScore(i);
    bitmasks[i] = line_filter | reader.getRecoverType(i);
  }

  if (++filling->num_sites == block_sites) {
    // write the previous block's output before starting this one, then
    // fill the other block while this one is processed
    if (running != nullptr) finish_block(output);
    start_block(filling);
    filling = (filling == &blocks[0]) ? &blocks[1] : &blocks[0];
  }
}

void IBD_Collection::purge(std::ostream &output) {
  if (running != nullptr) finish_block(output);
  if (filling->num_sites > 0) {
    start_block(filling);
    finish_block(output);
  }
  for (unsigned int i = 0; i < IBDs.size(); i++) IBDs[i].purge(output);
}

void IBD_Collection::process_block(const Block &block) {
  size_t num_samples = IBDs.size();
  for (size_t i = 0; i < num_samples; ++i) {
    for (size_t site = 0; site < block.num_sites; ++site) {
      size_t begin = buffer.text.size();
      size_t cell = site * num_samples + i;
      IBDs[i].add_lod(block.chromosomes[site], block.positions[site],
                      block.lod_scores[cell], block.bitmasks[cell],
                      buffered_output);
      size_t end = buffer.text.size();
      if (end != begin) lines.push_back({site, begin, end});
    }
  }
}

void IBD_Collection::start_block(Block *block) {
  {
    std::lock_guard<std::mutex> lock(mutex);
    running = block;
    block_ready = true;
    block_done = false;
  }
  work_ready.notify_one();
}

void IBD_Collection::finish_block(std::ostream &output) {
  {
    std::unique_lock<std::mutex> lock(mutex);
    work_done.wait(lock, [this] { return block_done; });
  }

  // lines are in sample order, so a stable sort by site gives
  // (site, sample) order, the order a site-by-site loop would write
  std::stable_sort(lines.begin(), lines.end(),
                   [](const Line &a, const Line &b) { return a.site < b.site; });
  for (const Line &line : lines)
    output.write(buffer.text.data() + line.begin, line.end - line.begin);
  buffer.text.clear();
  lines.clear();

  std::lock_guard<std::mutex> lock(mutex);
  running->num_sites = 0;
  running = nullptr;
  block_done = false;
}

void IBD_Collection::worker_loop() {
  std::unique_lock<std::mutex> lock(mutex);
  while (true) {
    work_ready.wait(lock, [this] { return stopping || block_ready; });
    if (stopping) return;
    block_ready = false;
    const Block &block = *running;

    lock.unlock();
    process_block(block);
    lock.lock();

    block_done = true;
    work_done.notify_one();
  }
}

void IBD_Collection::add_recorder(IBD_Collection::Recorder type) {
  switch (type) {
    case IBD_Collection::Recorder::counts:
      for (auto &ibd : IBDs)
        ibd.add_recorder(std::make_shared<CountRecorder>());
      break;
    case IBD_Collection::Recorder::sites:
      for (auto &ibd : IBDs) ibd.add_recorder(std::make_shared<SiteRecorder>());
      break;
    case IBD_Collection::Recorder::lods:
      for (auto &ibd : IBDs) ibd.add_recorder(std::make_shared<LODRecorder>());
      break;
  }
}

void IBD_Collection::writeHeader(std::ostream &strm) const {
  IBDs[0].writeHeader(strm);
}
