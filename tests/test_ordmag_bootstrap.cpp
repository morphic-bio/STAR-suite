/**
 * Prints the first step of cell calling on a raw matrix, with the default
 * expected number of cells and with the number estimated from the data.
 *
 * Build:
 *   g++ -O2 -std=c++17 -I../core/features/libscrna/include \
 *       tests/test_ordmag_bootstrap.cpp \
 *       core/features/libscrna/src/OrdMagStage.cpp \
 *       core/features/libscrna/src/CellNumberEstimate.cpp \
 *       -lpthread -o tests/test_ordmag_bootstrap
 *
 * Run:
 *   tests/test_ordmag_bootstrap <path-to-raw-matrix-dir>
 */

#include "OrdMagStage.h"
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>
#include <chrono>
#include <cstdlib>

using namespace std;

static vector<uint32_t> loadUMIcounts(const string& matrixDir) {
    string mtxPath = matrixDir + "/matrix.mtx";
    ifstream mtx(mtxPath);
    if (!mtx.is_open()) {
        cerr << "ERROR: Cannot open " << mtxPath << endl;
        exit(1);
    }

    // Skip comments
    string line;
    while (getline(mtx, line)) {
        if (line[0] != '%') break;
    }

    // Header: nFeatures nBarcodes nnz
    uint32_t nFeatures, nBarcodes, nnz;
    {
        istringstream iss(line);
        iss >> nFeatures >> nBarcodes >> nnz;
    }
    cerr << "Matrix: " << nFeatures << " features x " << nBarcodes << " barcodes, " << nnz << " entries" << endl;

    vector<uint32_t> umiCounts(nBarcodes, 0);
    uint32_t feat, bc, count;
    for (uint32_t i = 0; i < nnz; i++) {
        mtx >> feat >> bc >> count;
        if (bc >= 1 && bc <= nBarcodes) {
            umiCounts[bc - 1] += count;
        }
    }

    uint32_t nonzero = 0;
    for (auto c : umiCounts) if (c > 0) nonzero++;
    cerr << "Loaded " << nBarcodes << " barcodes, " << nonzero << " nonzero" << endl;

    return umiCounts;
}

int main(int argc, char* argv[]) {
    if (argc < 2) {
        cerr << "Usage: " << argv[0] << " <raw-matrix-dir>" << endl;
        cerr << "  e.g. " << argv[0] << " Solo.out/GeneFull/raw/" << endl;
        return 1;
    }

    string matrixDir = argv[1];
    vector<uint32_t> umiCounts = loadUMIcounts(matrixDir);
    uint32_t nCB = umiCounts.size();

    // Sort descending for reporting
    vector<uint32_t> sorted = umiCounts;
    sort(sorted.begin(), sorted.end(), greater<uint32_t>());

    cerr << "\nTop UMI counts: ";
    for (int i = 0; i < min(10, (int)nCB); i++) cerr << sorted[i] << " ";
    cerr << endl;

    // === Test 1: Old-style fixed nExpectedCells=3000 ===
    {
        cerr << "\n=== Test 1: Fixed nExpectedCells=3000 (current STAR behavior) ===" << endl;
        SimpleEmptyDropsParams params;
        params.nExpectedCells = 3000;
        params.maxPercentile = 0.99;
        params.maxMinRatio = 10.0;
        params.umiMin = 100;
        params.umiMinFracMedian = 0.01;
        params.candMaxN = 20000;
        params.indMin = 45000;
        params.indMax = 90000;

        auto t0 = chrono::steady_clock::now();
        SimpleEmptyDropsResult result = SimpleEmptyDropsStage::runCRSimpleFilter(umiCounts, nCB, params);
        auto t1 = chrono::steady_clock::now();
        double ms = chrono::duration<double, milli>(t1 - t0).count();

        cerr << "  nCellsSimple = " << result.nCellsSimple << endl;
        cerr << "  retainThreshold = " << result.retainThreshold << endl;
        cerr << "  medianVal = " << result.medianVal << endl;
        cerr << "  minUMI = " << result.minUMI << endl;
        cerr << "  elapsed = " << ms << " ms" << endl;

        cout << "FIXED: nCellsSimple=" << result.nCellsSimple
             << " retainThreshold=" << result.retainThreshold << endl;
    }

    // === Test 2: Expected number of cells estimated from the data ===
    {
        cerr << "\n=== Test 2: Expected number of cells estimated ===" << endl;
        SimpleEmptyDropsParams params;
        params.nExpectedCells = 0;  // estimate from the data
        params.maxPercentile = 0.99;
        params.maxMinRatio = 10.0;
        params.umiMin = 100;
        params.umiMinFracMedian = 0.01;
        params.candMaxN = 20000;
        params.indMin = 45000;
        params.indMax = 90000;
        params.useBootstrap = true;
        params.nBootstrapSamples = 100;
        params.recoveredCellsQuantile = 0.99;
        params.minRecoveredCells = 50;
        params.maxExpectedCells = 0;  // auto: indMin/2

        auto t0 = chrono::steady_clock::now();
        SimpleEmptyDropsResult result = SimpleEmptyDropsStage::runCRSimpleFilterBootstrap(umiCounts, nCB, params);
        auto t1 = chrono::steady_clock::now();
        double ms = chrono::duration<double, milli>(t1 - t0).count();

        cerr << "  estimated nExpectedCells = " << params.nExpectedCells << endl;
        cerr << "  nCellsSimple = " << result.nCellsSimple << endl;
        cerr << "  retainThreshold = " << result.retainThreshold << endl;
        cerr << "  medianVal = " << result.medianVal << endl;
        cerr << "  minUMI = " << result.minUMI << endl;
        cerr << "  elapsed = " << ms << " ms" << endl;

        cout << "BOOTSTRAP: estimated_recovered=" << params.nExpectedCells
             << " nCellsSimple=" << result.nCellsSimple
             << " retainThreshold=" << result.retainThreshold << endl;
    }

    return 0;
}
