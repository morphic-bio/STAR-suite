#include "SplitSeqTrim.h"
#include <cassert>
#include <iostream>
#include <string>

int main() {
    const std::string barcode = "ATCCACGTGCTTGAGACTGTGGACGTACGT";
    const std::string adapter = "ACGTACGTCCACAGTCTCAAGCACGTGGAT";
    assert(splitseq::readThroughAdapter(barcode.data(), barcode.size(), 0, barcode.size()) == adapter);
    const std::string cdna = "GATCTGCCAGTACCTCGTAGGTCATCGATGGCATGCATTCGAGCTCAGTCCATCGTCGAGCTACAGTCG";
    auto check = [&](std::string seq, const std::string& templateSeq, uint32_t overlap, uint32_t expected) {
        std::string quality(seq.size(), 'I'), original = seq, originalQuality = quality;
        const auto result = splitseq::trimReadThrough(&seq[0], &quality[0], seq.size(),
            templateSeq.data(), templateSeq.size(), 0, barcode.size(), overlap);
        assert(result.new_length == expected);
        assert(seq == original && quality == originalQuality);
        assert(!result.dropped && result.qual_trimmed_3p == 0);
    };
    check(cdna + adapter + "GATCGTAGTCTAG", barcode, 21, cdna.size());
    check(cdna + adapter.substr(0, 24), barcode, 21, cdna.size());
    check(cdna + adapter.substr(0, 10), barcode, 21, cdna.size() + 10);
    check(cdna, barcode, 21, cdna.size());
    std::string mismatch = adapter; mismatch[14] = mismatch[14] == 'A' ? 'C' : 'A';
    check(cdna + mismatch, barcode, 21, cdna.size());
    check(cdna + adapter.substr(0, 12) + adapter.substr(13), barcode, 21, cdna.size());
    check(adapter, barcode, 21, 0); // aligner handles empty insert; R2 still decoded
    check(cdna + adapter, barcode.substr(0, 10), 21, cdna.size() + adapter.size());
    std::string uncertain = barcode; uncertain[6] = 'N';
    check(cdna + adapter, uncertain, 21, cdna.size() + adapter.size());
    const std::string wrongBarcode = barcode.substr(0, barcode.size()-8) + "TTTTTTTT";
    check(cdna + adapter, wrongBarcode, 21, cdna.size() + adapter.size());
    assert(splitseq::readThroughAdapter(barcode.data(), barcode.size(), 100, 20).empty());
    std::cout << "PASS split-seq read-through trim boundaries, mate identity, partial/indel/short templates\n";
}
