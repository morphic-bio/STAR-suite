#include "SoloFeature.h"
#include "SplitSeq.h"
#include "streamFuns.h"
#include "TimeFunctions.h"
#include "serviceFuns.cpp"
#include "SequenceFuns.h"
#include "ErrorWarning.h"
#include "SoloFeatureTypes.h"

#include<unistd.h> // for get_current_dir
#include <chrono>

namespace {
double soloElapsedSeconds(const std::chrono::steady_clock::time_point &start)
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}
}

void SoloFeature::outputResults(bool cellFilterYes, string outputPrefixMat, const vector<uint32>* columns)
{    
    const auto outputStart = std::chrono::steady_clock::now();

    //make directories   
    createDirectory(outputPrefixMat,P.runDirPerm, "Solo output directory", P);
    /* old way, does not work when parent directores are needed
    if (mkdir(outputPrefixMat.c_str(),P.runDirPerm)!=0 && errno!=EEXIST) {//create directory
        exitWithError("EXITING because of fatal OUTPUT FILE error: could not create Solo output directory" + outputPrefixMat + 
                      "\nSOLUTION: check the path and permisssions\n",
                       std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
    };
    */
    
    /////////////////////////////////////////////////////////////
    //write features.tsv
    switch (featureType) {
        case SoloFeatureTypes::Gene :
        case SoloFeatureTypes::GeneFull :
        case SoloFeatureTypes::GeneFull_Ex50pAS :
        case SoloFeatureTypes::GeneFull_ExonOverIntron :
        case SoloFeatureTypes::Velocyto :
        case SoloFeatureTypes::VelocytoSimple :
        {
            ofstream &geneStr=ofstrOpen(outputPrefixMat+pSolo.outFileNames[1],ERROR_OUT, P);
            for (uint32 ii=0; ii<Trans.nGe; ii++) {
                geneStr << Trans.geID[ii] <<"\t"<< (Trans.geName[ii].empty() ? Trans.geID[ii] : Trans.geName[ii]);
                if (pSolo.outFormat.featuresGeneField3!="-") {
                    geneStr <<'\t'<< pSolo.outFormat.featuresGeneField3;
                };
                geneStr << '\n';
            };
            geneStr.close();
            break;
        };
        case SoloFeatureTypes::SJ :
            string sjout; //full path to SJ.out.tab with user-defined prefix
            if (P.outFileNamePrefix[0]=='/') {
                sjout = P.outFileNamePrefix + "SJ.out.tab";
            } else {
                char cwd [4096];
                getcwd(cwd,4096);
                sjout.append(cwd);
                sjout += '/' + P.outFileNamePrefix + "SJ.out.tab";
            };

            remove((outputPrefixMat+pSolo.outFileNames[1]).c_str()); //remove symlink before creating it
            if ( symlink(sjout.c_str(), (outputPrefixMat+pSolo.outFileNames[1]).c_str()) != 0 )
                 exitWithError("EXITING because of fatal OUTPUT FILE error: could not sym-link "
                      + sjout + " into " + outputPrefixMat+pSolo.outFileNames[1]
                      + "\nSOLUTION: check the path and permisssions\n",
                       std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
    };

    ////////////////////////////////////////////////////////////////////////////
    //write barcodes.tsv
    ofstream &cbStr=ofstrOpen(outputPrefixMat+pSolo.outFileNames[2],ERROR_OUT, P);
    const vector<string>& cbWLout =
        (pSolo.cbWLstrOut.size() == pSolo.cbWLstr.size()) ? pSolo.cbWLstrOut : pSolo.cbWLstr;
    vector<uint32> columnIndex;
    if (columns) {
        columnIndex.assign(pSolo.cbWLsize, UINT32_MAX);
        for (size_t i = 0; i < columns->size(); ++i) columnIndex[(*columns)[i]] = i;
    }
    const auto included = [&](uint32 c) { return !columns || columnIndex[indCB[c]] != UINT32_MAX; };
    uint64 outputCellCount = 0;
    uint64 nCellGeneEntries=0;//total number of non-zero cell/gene combinations (entries in the output matrix)
    if (cellFilterYes) {//filtered cells
        for (uint32 icb=0; icb<nCB; icb++) {
            if (filteredCells.filtVecBool[icb] && included(icb)) {
                cbStr << cbWLout[indCB[icb]] <<'\n';
                ++outputCellCount;
                nCellGeneEntries += nGenePerCB[icb];
            };
        };
    } else {//unfiltered cells
        outputCellCount = columns ? columns->size() : pSolo.cbWLsize;
        for (uint64 ii=0; ii<outputCellCount; ii++) {
             cbStr << cbWLout[columns ? (*columns)[ii] : ii] <<'\n';
        };
        for (uint32 icb=0; icb<nCB; icb++) {
            if (included(icb)) nCellGeneEntries += nGenePerCB[icb];
        };
    };
    cbStr.flush();   

    /////////////////////////////////////////////////////////////
    //output counting matrix
    
    for (uint32 iCol=1; iCol<countMatStride; iCol++) {

        string matrixFileName=outputPrefixMat;
        if (featureType == SoloFeatureTypes::Velocyto) {
            const array<string,3> velonames = {"spliced.mtx", "unspliced.mtx", "ambiguous.mtx"};
            matrixFileName += velonames[iCol-1];
            
        } else if (iCol>1 && cellFilterYes) {
            break; //if cellFilterYes, only output first iCol, since filtering is only done for it       
            
        } else if (pSolo.umiDedup.types.size()>1) {
            matrixFileName += "umiDedup-" + pSolo.umiDedup.typeNames[pSolo.umiDedup.types[iCol-1]] + ".mtx";
            
        } else {
            matrixFileName += pSolo.outFileNames[3];
        };
        ofstream &countMatrixStream=ofstrOpen(matrixFileName,ERROR_OUT, P);
        
        //header
        countMatrixStream <<"%%MatrixMarket matrix coordinate integer general\n";
        countMatrixStream <<"%\n";
        countMatrixStream << featuresNumber <<' '<< outputCellCount <<' '<< nCellGeneEntries << '\n';
        
        uint32  cbInd1=0;
        for (uint32 icb=0; icb<nCB; icb++) {
            if (cellFilterYes) {
                if (filteredCells.filtVecBool[icb] && included(icb)) {
                    ++cbInd1;
                } else {
                    continue;
                };
            } else {
                if (!included(icb)) continue;
                cbInd1=(columns ? columnIndex[indCB[icb]] : indCB[icb])+1;
            };
            for (uint32 ig=0; ig<nGenePerCB[icb]; ig++) {
                
                uint32 indG1=countCellGeneUMIindex[icb]+ig*countMatStride;
                
                //feature index, CB index, count
                countMatrixStream << countCellGeneUMI[indG1]+1 <<' '<< cbInd1 <<' '<< countCellGeneUMI[indG1+iCol] << '\n';
            };
        };

        countMatrixStream.close();
    };
    
    //////////////////////////////////////////// output unique+multimappers
    if (pSolo.multiMap.yes.multi && !cellFilterYes
        && (featureType == SoloFeatureTypes::Gene || featureType == SoloFeatureTypes::GeneFull
         || featureType == SoloFeatureTypes::GeneFull_ExonOverIntron || featureType == SoloFeatureTypes::GeneFull_Ex50pAS) ) {
                          //skipping unique
        nUMIperCBmulti.resize(nCB);
        nGenePerCBmulti.resize(nCB);
        bool nGeneUMIperCBmultiFill = true; //if true, need to fill the arrays

        for (const auto &iMult: pSolo.multiMap.types) {               
            for (uint32 iDed=0; iDed<pSolo.umiDedup.yes.N; iDed++) {
                string matrixFileName=outputPrefixMat + "UniqueAndMult-" + pSolo.multiMap.typeNames[iMult];
                if (pSolo.umiDedup.types.size()>1) {
                    matrixFileName += "_umiDedup-" + pSolo.umiDedup.typeNames[pSolo.umiDedup.types[iDed]];
                };
                matrixFileName += ".mtx";

                uint32 mIndex = pSolo.multiMap.countInd.I[iMult] + iDed;
                    
                //string matOutString;
                //matOutString.reserve(100000000);
                std::ostringstream matOutStringStream;//(matOutString);
                    
                nCellGeneEntries = 0;
                    
                uint32  cbInd1=0;
                for (uint32 icb=0; icb<nCB; icb++) {
                    if (!included(icb)) continue;
                cbInd1=(columns ? columnIndex[indCB[icb]] : indCB[icb])+1;
                    
                    /* just unique
                    for (uint32 igm=countCellGeneUMIindex[icb]; igm<countCellGeneUMIindex[icb+1]; igm+=countMatStride) {
                                               
                        //feature index, CB index, count
                        matOutString += to_string(countCellGeneUMI[igm]+1) +' '+ to_string(cbInd1) +' '+ to_string(countCellGeneUMI[igm+iDed]) + '\n';
                        
                        ++nCellGeneEntries;
                    };
                    */
                    
                    /*//just multiple
                    for (uint32 igm=countMatMult.i[icb]; igm<countMatMult.i[icb+1]; igm+=countMatMult.s) {                      
                        matOutStringStream << int(countMatMult.m[igm])+1 <<' '<< cbInd1 <<' '<< countMatMult.m[igm+mIndex] <<'\n';
                        ++nCellGeneEntries;
                    };
                    */
                    
                    //if (false)
                    {//sum unique+multiple: go over sorted lists. TODO: use a map to combine (check efficiency)
                        auto igm1 = countCellGeneUMIindex[icb];
                        auto igm2 = countMatMult.i[icb];
                        while ( igm1<countCellGeneUMIindex[icb+1] || igm2<countMatMult.i[icb+1] ) {
                            uint32 g1,c1=0,g2;
                            double c2=0;
                            
                            if (igm1<countCellGeneUMIindex[icb+1]) {
                                g1 = countCellGeneUMI[igm1];
                                c1 = countCellGeneUMI[igm1+1+iDed];
                            } else {
                                g1 = (uint32)-1;
                            };
                            
                            if (igm2<countMatMult.i[icb+1]) {
                                g2 = countMatMult.m[igm2];
                                c2 = countMatMult.m[igm2+mIndex];                                
                            } else {
                                g2 = (uint32)-1;
                            };
                            
                            if (g1<g2) {//only unique counts for this gene
                                matOutStringStream << g1+1 <<' '<< cbInd1 <<' '<< c1 <<'\n';
                                igm1 += countMatStride;
                            } else if (g1>g2) {//only multiple counts for this gene
                                matOutStringStream << g2+1 <<' '<< cbInd1 <<' '<< c2 <<'\n';
                                igm2 += countMatMult.s;
                                if (nGeneUMIperCBmultiFill) {
                                    nUMIperCBmulti[icb] += c2;
                                    nGenePerCBmulti[icb]++;
                                };
                            } else {//unique and multiple counts for this gene
                                matOutStringStream << g1+1 <<' '<< cbInd1 <<' '<< c1+c2 <<'\n';
                                igm1 += countMatStride;
                                igm2 += countMatMult.s;
                                if (nGeneUMIperCBmultiFill) {
                                    nUMIperCBmulti[icb] += c2;
                                };                                
                            };
                            
                            ++nCellGeneEntries;
                        };
                    };
                };
                //matOutStringStream.flush();
                nGeneUMIperCBmultiFill = false; //arrays were filled - only do it once


                ofstream &countMatrixStream=ofstrOpen(matrixFileName, ERROR_OUT, P);
                
                //header
                countMatrixStream <<"%%MatrixMarket matrix coordinate real general\n";
                countMatrixStream <<"%\n";
                countMatrixStream << featuresNumber <<' '<< pSolo.cbWLsize <<' '<< nCellGeneEntries << '\n';
                countMatrixStream << matOutStringStream.str();

                countMatrixStream.close();
            };
        };
    };
    P.inOut->logMain << "Solo timing: outputResults(" << (cellFilterYes ? "filtered" : "raw") << ") "
                     << soloElapsedSeconds(outputStart) << " s" << endl;
};

void SoloFeature::outputSplitseqSamples()
{
    const auto& sampleMap = *pSolo.splitseqSampleMap;
    auto names = sampleMap.samples();
    names.push_back("unassigned");
    vector<vector<uint32>> columns(names.size());
    for (uint32 i = 0; i < pSolo.cbWLsize; ++i)
        columns[sampleMap.sampleForCell(pSolo.cbWLstr[i])].push_back(i);
    vector<uint64> umis(names.size(), 0), called(names.size(), 0), counted(names.size(), 0);
    vector<uint32> calledUMIs;
    for (uint32 c = 0; c < nCB; ++c) {
        const auto s = sampleMap.sampleForCell(pSolo.cbWLstr[indCB[c]]);
        umis[s] += nUMIperCB[c];
        ++counted[s];
        if (pSolo.cellFilter.type[0] != "None" && filteredCells.filtVecBool[c]) {
            ++called[s];
            calledUMIs.push_back(nUMIperCB[c]);
        }
    }
    // Independent sample calls need not be the top N pooled cells. Compute the
    // union median from called cells, excluding unassigned/high-count ambient.
    if (!calledUMIs.empty()) {
        std::sort(calledUMIs.begin(), calledUMIs.end(), std::greater<uint32>());
        filteredCells.medianUMIperCell = calledUMIs[calledUMIs.size() / 2];
    }
    ofstream& summary = ofstrOpen(outputPrefix + "Sample.stats.tsv", ERROR_OUT, P);
    summary << "sample\traw_barcodes\tcounted_barcodes\traw_umis\tcalled_cells\n";
    for (size_t s = 0; s < names.size(); ++s) {
        const string dir = outputPrefix + "samples/" + names[s] + "/";
        outputResults(false, dir + "raw/", &columns[s]);
        if (s < sampleMap.samples().size() && pSolo.cellFilter.type[0] != "None")
            outputResults(true, dir + "filtered/", &columns[s]);
        summary << names[s] << '\t' << columns[s].size() << '\t' << counted[s] << '\t'
                << umis[s] << '\t' << called[s] << '\n';
    }
    summary.close();
}
