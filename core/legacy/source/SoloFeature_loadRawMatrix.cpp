#include "SoloFeature.h"
#include "MexReader.h"
#include "streamFuns.h"
#include "ErrorWarning.h"
#include "SoloFeatureTypes.h"
#include "serviceFuns.cpp"

void SoloFeature::loadRawMatrix()
{    
    //make directories
    if (P.runModeIn.size()<3) {
        string errOut = "Exiting because of fatal PARAMETER error: --runMode soloCellFiltering should contain paths to count matrix input directorry and output prefix.";
        errOut       += "\nSOLUTION: re-run with --runMode soloCellFiltering </path/to/raw/count/dir/> </path/to/output/prefix>\n";
        exitWithError(errOut, std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
    };
    
    string inputPrefix= P.runModeIn[1] + '/';
    outputPrefix= P.runModeIn[2];
    outputPrefixFiltered= outputPrefix;

    /////////////////////////////////////////////////////////////
    //load counting matrix
    string matrixFileName=inputPrefix+pSolo.outFileNames[3];
    const string barcodePath = inputPrefix + pSolo.outFileNames[2];
    const string featurePath = inputPrefix + pSolo.outFileNames[1];
    ifstream& wlstream = ifstrOpen(barcodePath, ERROR_OUT, "Check the barcodes file", P);
    ifstream& infeat = ifstrOpen(featurePath, ERROR_OUT, "Check the features file", P);
    countMatStride = 3; // gene, cell, count until sorted
    uint64 nTot = 0;
    try {
        mex::Reader matrix(matrixFileName);
        string line;
        pSolo.cbWLstr.clear();
        while (getline(wlstream, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) throw runtime_error("Empty barcode in " + barcodePath);
            pSolo.cbWLstr.push_back(line);
        }
        size_t nFeatures = 0;
        while (getline(infeat, line)) {
            if (line.empty() || line[0] == '\r' || line[0] == '\t')
                throw runtime_error("Empty feature in " + featurePath);
            ++nFeatures;
        }
        if (wlstream.bad() || infeat.bad()) throw runtime_error("Error reading MEX axes");
        matrix.checkAxes(nFeatures, pSolo.cbWLstr.size());
        featuresNumber = matrix.rows();
        nTot = matrix.entries();
        if (!nTot) throw runtime_error("No counts detected in " + matrixFileName);
        if (nTot > UINT32_MAX / countMatStride)
            throw runtime_error("Matrix exceeds 32-bit sparse offset capacity");
        countCellGeneUMI.clear();
        countCellGeneUMI.reserve(nTot * countMatStride);
        uint32_t row, col;
        double value;
        while (matrix.next(row, col, value)) {
            const double count = std::round(value);
            if (count > UINT32_MAX) throw runtime_error("Count out of range in " + matrixFileName);
            countCellGeneUMI.push_back(row - 1);
            countCellGeneUMI.push_back(col - 1);
            countCellGeneUMI.push_back(static_cast<uint32_t>(count));
        }
        pSolo.cbWLstrOut = pSolo.cbWLstr;
    } catch (const runtime_error& e) {
        exitWithError("EXITING because of fatal MEX input error: " + string(e.what()) + "\n",
                      std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
    }

    qsort((void*) countCellGeneUMI.data(), nTot, countMatStride*sizeof(countCellGeneUMI[0]), funCompareTypeSecondFirst<uint32>);
    
    
    //count number of detected cell
    nCB=0;
    uint32 ciprev=(uint32) -1;
    for (uint32 ii=0; ii<nTot; ii++) {
        uint32 ci1=countCellGeneUMI[ii*countMatStride+1];
        if (ci1!=ciprev) {//new cell
            ciprev=ci1;
            nCB++;
        };
    };    
    
    indCB.resize(nCB);
    countCellGeneUMIindex.resize(nCB);
    nUMIperCB.resize(nCB,0);
    nGenePerCB.resize(nCB,0);
    nReadPerCB.resize(nCB,0);
    
    nCB=(uint32) -1;
    ciprev=(uint32) -1;
    for (uint32 ii=0; ii<nTot; ii++) {
        uint32 ci1 = countCellGeneUMI[ii*countMatStride+1];
        if (ci1 != ciprev) {//new cell
            ciprev = ci1;
            nCB++;
            indCB[nCB] = ci1;
            countCellGeneUMIindex[nCB] = ii*countMatStride;
        };
        nGenePerCB[nCB]++;
        nUMIperCB[nCB] += countCellGeneUMI[ii*countMatStride+2];
        countCellGeneUMI[ii*countMatStride+1]=countCellGeneUMI[ii*countMatStride+2];//replace cell with count to keep standard convention about countCellGeneUMI
    };
    nCB++; //the loop above uses nCB as the 0-based index of the current cell; restore the number of cells, otherwise the last cell is left out of filtering

    {// Copy features only after the entire matrix has been validated.
        infeat.clear();
        infeat.seekg(0);
        if (!infeat) exitWithError("Cannot rewind " + featurePath, std::cerr,
                                  P.inOut->logMain, EXIT_CODE_PARAMETER, P);
        createDirectory(outputPrefixFiltered, P.runDirPerm, "Solo output directory", P);
        std::ofstream &outfeat = ofstrOpen(outputPrefixFiltered + pSolo.outFileNames[1], ERROR_OUT, P);
        outfeat << infeat.rdbuf();
        outfeat.close();
    };
    
    return;
};
