// Exercise the actual merge, column projection, COO and CSR code in libstar_suite.
#include "PfMultiMerge.h"
#include <iostream>
#include <stdexcept>

static void checkWriter(const std::string& dir) {
    const std::vector<std::string> barcodes{"AAAA"}, features{"alpha"};
    const auto prefix = dir + "/";
    for (const bool csr : {false, true}) {
        const int rc = csr ? MexWriter::writeMexCsr(prefix, barcodes, features,
                                                   {0, 4, 0, 0}, {0, 4}, 2, 2)
                           : MexWriter::writeMex(prefix, barcodes, features,
                                                {{0, 0, 4}, {0, 0, 0}}, -1, 2);
        if (rc) throw std::runtime_error("valid MEX write failed");
        if (MexWriter::writeMex(prefix, barcodes, features, {{1, 0, 9}}) == 0 ||
            MexWriter::writeMex(prefix, barcodes, features, {{0, 1, 9}}) == 0 ||
            MexWriter::writeMexCsr(prefix, barcodes, features, {1, 9}, {0, 2}, 2, 1) == 0)
            throw std::runtime_error("invalid MEX write succeeded");
        const auto data = PfMultiMerge::readMex(dir);
        if (data.features != features || data.barcodes != barcodes ||
            data.triplets.size() != 2 || data.triplets[0].count != 4 || data.triplets[1].count != 0)
            throw std::runtime_error("invalid write damaged the previous matrix");
    }
}

int main(int argc, char **argv) {
    if (argc != 3) return 2;
    const std::string mode(argv[1]), dir(argv[2]);
    try {
        if (mode == "writer") {
            checkWriter(dir);
        } else if (mode == "merge") {
            const auto data = PfMultiMerge::readMex(dir);
            for (const auto& t : data.triplets)
                std::cout << t.gene_idx + 1 << ' ' << t.cell_idx + 1 << ' ' << t.count << '\n';
        } else if (mode == "subset") {
            const auto axes = PfMultiMerge::readMexAxes(dir);
            PfMultiMerge::streamMatrixColumnSubset(PfMultiMerge::resolveMexFile(dir, "matrix.mtx"),
                dir + "/subset.mtx.gz", PfMultiMerge::buildColumnRemap({1}, axes.barcodes.size()),
                axes.features.size(), 1);
        } else return 2;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
