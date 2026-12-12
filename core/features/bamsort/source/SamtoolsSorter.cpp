#include "SamtoolsSorter.h"
#include "BAMfunctions.h"
#include "ErrorWarning.h"
#include "Parameters.h"
#include SAMTOOLS_BGZF_H
#include SAMTOOLS_SAM_H
#include <algorithm>
#include <fstream>
#include <cstring>
#include <pthread.h>
#include <queue>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <unistd.h>

[[noreturn]] void SamtoolsSorter::spillError(const string& path, const string& reason, int code) {
    const string message = "EXITING because of fatal ERROR: BAM spill file " + path + ": " + reason +
        "\nSOLUTION: check temporary storage, free space and the open file limit.";
    exitWithError(message, std::cerr, P_.inOut->logMain, code, P_);
    std::exit(code);
}

// The writer's record count distinguishes normal exhaustion from a short file,
// even when a whole number of records disappeared. Check sizes before merging.
struct SamtoolsSorter::SpillFileReader {
    SamtoolsSorter& owner;
    const SpillFile& file;
    ifstream stream;
    BAMRecord currentRecord;
    uint64_t remaining;
    bool hasRecord = false;
    int sourceId;

    SpillFileReader(SamtoolsSorter& sorter, size_t id)
        : owner(sorter), file(sorter.spillFiles_[id]),
          stream(file.path, std::ios::binary | std::ios::ate),
          remaining(file.records), sourceId(static_cast<int>(id)) {
        if (!stream) owner.spillError(file.path, "cannot open for reading", EXIT_CODE_FILE_OPEN);
        if (stream.tellg() != static_cast<std::streamoff>(file.bytes)) {
            owner.spillError(file.path, "wrong size, expected " + to_string(file.bytes) +
                             " bytes for " + to_string(file.records) + " records", EXIT_CODE_INCONSISTENT_DATA);
        }
        if (!stream.seekg(0)) owner.spillError(file.path, "cannot rewind", EXIT_CODE_INPUT_FILES);
    }

    bool readNext() {
        if (remaining == 0) {
            if (stream.peek() != std::char_traits<char>::eof() || stream.bad()) {
                owner.spillError(file.path, "unexpected data or read error after last record",
                                 EXIT_CODE_INCONSISTENT_DATA);
            }
            hasRecord = false;
            return false;
        }

        uint32_t size;
        uint8_t hasYFlag;
        if (!stream.read(reinterpret_cast<char*>(&size), sizeof(size)) ||
            !stream.read(reinterpret_cast<char*>(&hasYFlag), sizeof(hasYFlag)) ||
            !stream.read(reinterpret_cast<char*>(&currentRecord.readId), sizeof(currentRecord.readId)) ||
            !stream.read(reinterpret_cast<char*>(&currentRecord.inputOrder), sizeof(currentRecord.inputOrder))) {
            owner.spillError(file.path, "cannot read complete record header", EXIT_CODE_INPUT_FILES);
        }
        if (size < 36 || size > file.maxRecordSize || hasYFlag > 1) {
            owner.spillError(file.path, "invalid record header", EXIT_CODE_INCONSISTENT_DATA);
        }
        currentRecord.size = size;
        currentRecord.hasY = (hasYFlag != 0);
        delete[] currentRecord.data;
        currentRecord.data = nullptr;
        currentRecord.data = new char[size];
        if (!stream.read(currentRecord.data, size)) {
            owner.spillError(file.path, "cannot read complete BAM record", EXIT_CODE_INPUT_FILES);
        }
        uint32_t blockSize;
        memcpy(&blockSize, currentRecord.data, sizeof(blockSize));
        if (blockSize != size - sizeof(blockSize)) {
            owner.spillError(file.path, "inconsistent BAM block size", EXIT_CODE_INCONSISTENT_DATA);
        }
        --remaining;
        hasRecord = true;
        return true;
    }
};

SamtoolsSorter::SamtoolsSorter(uint64_t maxRAM, int nThreads, const string& tmpDir, Parameters& P, bool noSort)
    : maxRAM_(maxRAM), nThreads_(nThreads), tmpDir_(tmpDir), P_(P), noSort_(noSort),
      currentRAM_(0), nextInputOrder_(0), finalized_(false),
      fifoRecordIdx_(0), fifoSpillFileIdx_(0)
{
    records_.reserve(100000); // Pre-allocate space
    pthread_mutex_init(&bufferMutex_, nullptr);
}

SamtoolsSorter::~SamtoolsSorter() {
    cleanupSpillFiles();
    pthread_mutex_destroy(&bufferMutex_);
}


void SamtoolsSorter::addRecord(const char* bamData, uint32_t bamSize, uint32_t readId, bool hasY) {
    if (bamSize == 0) return;
    
    BAMRecord record;
    record.size = bamSize;
    record.hasY = hasY;
    record.readId = readId;
    record.data = new char[bamSize];
    memcpy(record.data, bamData, bamSize);
    
    // Quick check without lock for common case
    bool needSpill = false;
    {
        pthread_mutex_lock(&bufferMutex_);
        record.inputOrder = nextInputOrder_++;
        records_.push_back(std::move(record));
        // Estimate RAM usage: record data + overhead
        currentRAM_ += bamSize + sizeof(BAMRecord) + 64; // 64 bytes overhead per record
        
        // Check if we need to spill to disk
        if (currentRAM_ > maxRAM_ && maxRAM_ > 0 && !records_.empty()) {
            needSpill = true;
        }
        pthread_mutex_unlock(&bufferMutex_);
    }
    
    // Spill outside the lock to avoid blocking writers
    if (needSpill) {
        sortAndSpill();
    }
}

void SamtoolsSorter::sortAndSpill() {
    // Lock only to extract records, then release for sorting/writing
    std::vector<BAMRecord> recordsToSpill;
    size_t ordinal;
    {
        pthread_mutex_lock(&bufferMutex_);
        if (records_.empty()) {
            pthread_mutex_unlock(&bufferMutex_);
            return;
        }
        // Move all records out (no copy due to move semantics)
        // Reserve the FIFO position before concurrent writers release the lock.
        ordinal = spillFiles_.size();
        spillFiles_.emplace_back();
        recordsToSpill = std::move(records_);
        records_.clear();
        currentRAM_ = 0;
        pthread_mutex_unlock(&bufferMutex_);
    }
    
    // Sort records by SortKey + QNAME (outside lock) - skip if noSort_ mode
    if (!noSort_) {
        std::sort(recordsToSpill.begin(), recordsToSpill.end(), BAMRecordComparator());
    }
    
    // The coordinate sorter and CB/UB buffer can share a temporary directory.
    SpillFile spill;
    spill.path = tmpDir_ + "/samtools_sort_spill_XXXXXX.dat";
    const int fd = mkstemps(&spill.path[0], 4);
    if (fd < 0) spillError(spill.path, "cannot create", EXIT_CODE_FILE_OPEN);
    FILE* out = fdopen(fd, "wb");
    if (!out) {
        close(fd);
        remove(spill.path.c_str());
        spillError(spill.path, "cannot open for writing", EXIT_CODE_FILE_OPEN);
    }

    // [bamSize:uint32][hasY:uint8][readId:uint32][inputOrder:uint64][bamData:bytes]
    bool ok = true;
    for (const auto& record : recordsToSpill) {
        const uint8_t hasYFlag = record.hasY ? 1 : 0;
        if (fwrite(&record.size, sizeof(record.size), 1, out) != 1 ||
            fwrite(&hasYFlag, sizeof(hasYFlag), 1, out) != 1 ||
            fwrite(&record.readId, sizeof(record.readId), 1, out) != 1 ||
            fwrite(&record.inputOrder, sizeof(record.inputOrder), 1, out) != 1 ||
            fwrite(record.data, 1, record.size, out) != record.size) {
            ok = false;
            break;
        }
        spill.bytes += sizeof(record.size) + sizeof(hasYFlag) + sizeof(record.readId)
                     + sizeof(record.inputOrder) + record.size;
        spill.maxRecordSize = std::max(spill.maxRecordSize, record.size);
        ++spill.records;
    }
    if (ferror(out)) ok = false;
    if (fclose(out) != 0 || !ok) {
        remove(spill.path.c_str());
        spillError(spill.path, "write or close failed", EXIT_CODE_FILE_WRITE);
    }
    pthread_mutex_lock(&bufferMutex_);
    spillFiles_[ordinal] = std::move(spill);
    pthread_mutex_unlock(&bufferMutex_);
}

void SamtoolsSorter::finalize() {
    if (finalized_) return;
    
    pthread_mutex_lock(&bufferMutex_);
    
    // Sort remaining in-memory records (skip if noSort_ mode)
    if (!records_.empty() && !noSort_) {
        std::sort(records_.begin(), records_.end(), BAMRecordComparator());
    }
    
    // Every registered file contains at least one record. Never skip a reader,
    // since the merge heap uses its ordinal as an index into spillReaders_.
    for (size_t i = 0; i < spillFiles_.size(); ++i) {
        spillReaders_.push_back(new SpillFileReader(*this, i));
        spillReaders_.back()->readNext();
    }
    if (noSort_) {
        fifoRecordIdx_ = 0;
        fifoSpillFileIdx_ = 0;
    } else {
        initializeKWayMerge();
    }

    finalized_ = true;
    pthread_mutex_unlock(&bufferMutex_);
}

void SamtoolsSorter::clearReturnedRecord() {
    if (returnedRecord_.data) {
        delete[] returnedRecord_.data;
        returnedRecord_.data = nullptr;
        returnedRecord_.size = 0;
        returnedRecord_.hasY = false;
        returnedRecord_.readId = 0;
        returnedRecord_.inputOrder = 0;
    }
}

void SamtoolsSorter::initializeKWayMerge() {
    mergeHeap_.clear();
    
    // Add in-memory records to heap (if any)
    if (!records_.empty()) {
        HeapEntry entry;
        entry.coordKey = SamtoolsSorterHelpers::computeCoordKey(records_[0].data);
        entry.reverseKey = SamtoolsSorterHelpers::computeReverseKey(records_[0].data);
        entry.readId = records_[0].readId;
        entry.inputOrder = records_[0].inputOrder;
        entry.sourceId = -1;  // -1 indicates in-memory source
        entry.recordIdx = 0;   // First record in sorted vector
        entry.bamPtr = records_[0].data;  // Pointer to BAM buffer for recomputing coord
        // Initialize record to empty for in-memory (we use recordIdx to index into records_)
        entry.record.data = nullptr;
        entry.record.size = 0;
        entry.record.hasY = false;
        entry.record.readId = 0;
        entry.record.inputOrder = 0;
        mergeHeap_.push_back(std::move(entry));
    }
    
    for (SpillFileReader* reader : spillReaders_) {
        HeapEntry entry;
        entry.coordKey = SamtoolsSorterHelpers::computeCoordKey(reader->currentRecord.data);
        entry.reverseKey = SamtoolsSorterHelpers::computeReverseKey(reader->currentRecord.data);
        entry.readId = reader->currentRecord.readId;
        entry.inputOrder = reader->currentRecord.inputOrder;
        entry.sourceId = reader->sourceId;
        entry.recordIdx = 0;  // Unused for spill files
        entry.bamPtr = reader->currentRecord.data;  // Pointer to BAM buffer for recomputing coord
        // CRITICAL: Copy record data into heap entry so it persists after readNext() advances
        entry.record.size = reader->currentRecord.size;
        entry.record.hasY = reader->currentRecord.hasY;
        entry.record.readId = reader->currentRecord.readId;
        entry.record.inputOrder = reader->currentRecord.inputOrder;
        entry.record.data = new char[reader->currentRecord.size];
        memcpy(entry.record.data, reader->currentRecord.data, reader->currentRecord.size);
        mergeHeap_.push_back(std::move(entry));
    }

    // Build min-heap using explicit comparator: coord, strand, then input order.
    std::make_heap(mergeHeap_.begin(), mergeHeap_.end(), heapLess_);
}

bool SamtoolsSorter::nextRecord(const char** bamData, uint32_t* bamSize, uint32_t* readId, bool* hasY) {
    if (!finalized_) {
        finalize();
    }
    
    // Free previous spill-return buffer (contract: valid until next call)
    clearReturnedRecord();
    
    // Deterministic order mode: emit records in a fixed order (no sorting)
    // Order: spill files first (in spill creation order), then in-memory records
    if (noSort_) {
        // First, iterate through spill files in creation order
        while (fifoSpillFileIdx_ < spillReaders_.size()) {
            SpillFileReader* reader = spillReaders_[fifoSpillFileIdx_];
            if (reader->hasRecord) {
                // Copy the record to returnedRecord_ for persistence
                returnedRecord_.size = reader->currentRecord.size;
                returnedRecord_.hasY = reader->currentRecord.hasY;
                returnedRecord_.readId = reader->currentRecord.readId;
                returnedRecord_.inputOrder = reader->currentRecord.inputOrder;
                returnedRecord_.data = new char[returnedRecord_.size];
                memcpy(returnedRecord_.data, reader->currentRecord.data, returnedRecord_.size);
                
                *bamData = returnedRecord_.data;
                *bamSize = returnedRecord_.size;
                *readId = returnedRecord_.readId;
                *hasY = returnedRecord_.hasY;
                
                // Advance reader
                reader->readNext();
                return true;
            }
            // Current spill file exhausted, move to next
            fifoSpillFileIdx_++;
        }
        
        // Then, return in-memory records (these are the most recent)
        if (fifoRecordIdx_ < records_.size()) {
            BAMRecord& rec = records_[fifoRecordIdx_];
            *bamData = rec.data;
            *bamSize = rec.size;
            *readId = rec.readId;
            *hasY = rec.hasY;
            fifoRecordIdx_++;
            return true;
        }
        
        // No more records
        return false;
    }
    
    // K-way merge using min-heap: coord (tid<<32|pos), strand, then input order.
    while (!mergeHeap_.empty()) {
        // Get smallest entry from heap (coord, strand, then input order)
        std::pop_heap(mergeHeap_.begin(), mergeHeap_.end(), heapLess_);
        HeapEntry top = std::move(mergeHeap_.back());  // Move instead of copy to avoid double-free
        mergeHeap_.pop_back();
        
        // Get the record for this entry
        BAMRecord* record = nullptr;
        if (top.sourceId == -1) {
            // In-memory source - use recordIdx to get the correct record
            if (top.recordIdx >= records_.size()) {
                continue;  // Invalid index, try next heap entry
            }
            record = &records_[top.recordIdx];
        } else {
            // Spill file source - move record into persistent buffer for this call
            returnedRecord_ = std::move(top.record);
            record = &returnedRecord_;
        }
        
        if (record == nullptr || record->data == nullptr) {
            continue;
        }
        
        // Advance the source for the record we're returning
        if (top.sourceId == -1) {
            // Advance to next in-memory record
            size_t nextIdx = top.recordIdx + 1;
            
            // Push next in-memory record if available
            if (nextIdx < records_.size()) {
                HeapEntry nextEntry;
                nextEntry.coordKey = SamtoolsSorterHelpers::computeCoordKey(records_[nextIdx].data);
                nextEntry.reverseKey = SamtoolsSorterHelpers::computeReverseKey(records_[nextIdx].data);
                nextEntry.readId = records_[nextIdx].readId;
                nextEntry.inputOrder = records_[nextIdx].inputOrder;
                nextEntry.sourceId = -1;
                nextEntry.recordIdx = nextIdx;
                nextEntry.bamPtr = records_[nextIdx].data;
                // Initialize record to empty for in-memory (we use recordIdx to index into records_)
                nextEntry.record.data = nullptr;
                nextEntry.record.size = 0;
                nextEntry.record.hasY = false;
                nextEntry.record.readId = 0;
                nextEntry.record.inputOrder = 0;
                mergeHeap_.push_back(std::move(nextEntry));
                std::push_heap(mergeHeap_.begin(), mergeHeap_.end(), heapLess_);
            }
        } else {
            // Read next record from this spill file
            SpillFileReader* reader = spillReaders_[top.sourceId];
            if (reader->readNext()) {
                // Push next record from this source
                HeapEntry nextEntry;
                nextEntry.coordKey = SamtoolsSorterHelpers::computeCoordKey(reader->currentRecord.data);
                nextEntry.reverseKey = SamtoolsSorterHelpers::computeReverseKey(reader->currentRecord.data);
                nextEntry.readId = reader->currentRecord.readId;
                nextEntry.inputOrder = reader->currentRecord.inputOrder;
                nextEntry.sourceId = reader->sourceId;
                nextEntry.recordIdx = 0;  // Unused for spill files
                nextEntry.bamPtr = reader->currentRecord.data;
                // CRITICAL: Copy record data into heap entry so it persists after readNext() advances
                nextEntry.record.size = reader->currentRecord.size;
                nextEntry.record.hasY = reader->currentRecord.hasY;
                nextEntry.record.readId = reader->currentRecord.readId;
                nextEntry.record.inputOrder = reader->currentRecord.inputOrder;
                nextEntry.record.data = new char[reader->currentRecord.size];
                memcpy(nextEntry.record.data, reader->currentRecord.data, reader->currentRecord.size);
                mergeHeap_.push_back(std::move(nextEntry));
                std::push_heap(mergeHeap_.begin(), mergeHeap_.end(), heapLess_);
            } else {
                // File exhausted, will be cleaned up later
            }
        }
        
        // Return the record (spill records are buffered until the next call)
        *bamData = record->data;
        *bamSize = record->size;
        *readId = record->readId;
        *hasY = record->hasY;
        
        return true;
    }
    
    return false;
}

void SamtoolsSorter::cleanupSpillFiles() {
    // Close and delete all spill file readers
    for (auto* reader : spillReaders_) {
        delete reader;
    }
    spillReaders_.clear();
    
    // Delete spill files
    for (const SpillFile& spillFile : spillFiles_) {
        remove(spillFile.path.c_str());
    }
    spillFiles_.clear();
}
