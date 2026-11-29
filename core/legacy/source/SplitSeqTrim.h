#ifndef STAR_SPLITSEQ_TRIM_H
#define STAR_SPLITSEQ_TRIM_H

#include "libtrim/trim.h"
#include <string>

namespace splitseq {

// A per-record adapter template from the separate barcode read. No barcode
// correction or alias replacement: this is the sequence of this molecule.
inline std::string readThroughAdapter(const char* barcode, uint32_t barcodeLength,
                                     uint32_t offset, uint32_t length) {
    if (offset > barcodeLength || length > barcodeLength - offset) return {};
    std::string adapter(length, 'N');
    for (uint32_t i = 0; i < length; ++i) {
        char complement;
        switch (barcode[offset + i]) {
            case 'A': complement = 'T'; break;
            case 'C': complement = 'G'; break;
            case 'G': complement = 'C'; break;
            case 'T': complement = 'A'; break;
            default: return {}; // missing/uncertain template: leave cDNA alone
        }
        adapter[length - i - 1] = complement;
    }
    return adapter;
}

inline TrimResult trimReadThrough(char* cdna, char* quality, uint32_t cdnaLength,
                                  const char* barcode, uint32_t barcodeLength,
                                  uint32_t offset, uint32_t length, uint32_t minOverlap) {
    const auto adapter = readThroughAdapter(barcode, barcodeLength, offset, length);
    if (adapter.empty()) return {cdnaLength, 0, 0, 0, false};
    TrimParams params;
    trim_params_init(&params);
    params.quality_cutoff = 0; // isolate construct removal from quality filtering
    params.min_length = 0; // the existing aligner decides whether cDNA is usable
    params.min_overlap = minOverlap;
    return trim_read(cdna, quality, cdnaLength, adapter.c_str(), &params);
}

} // namespace splitseq
#endif
