#include "Transcriptome.h"
#include "streamFuns.h"
#include "GlobalVariables.h"
#include "ErrorWarning.h"
#include "serviceFuns.cpp"

#include <unordered_map>

Transcriptome::Transcriptome(const Transcriptome &other)
    : trInfoDir(other.trInfoDir),
      trID(other.trID),
      geID(other.geID),
      geName(other.geName),
      geBiotype(other.geBiotype),
      geIDCanonical(other.geIDCanonical),
      nTr(other.nTr),
      nGe(other.nGe),
      geStr(other.geStr),
      trS(other.trS),
      trE(other.trE),
      trEmax(other.trEmax),
      nEx(other.nEx),
      trExN(other.trExN),
      trExI(other.trExI),
      trStr(other.trStr),
      exSE(other.exSE),
      exLenCum(other.exLenCum),
      trGene(other.trGene),
      trLen(other.trLen),
      exG(other.exG),
      geneFull(other.geneFull),
      quants(nullptr),
      P(other.P),
      ownsData_(false)
{}

Transcriptome::Transcriptome (Parameters &Pin)
    : trInfoDir(),
      trID(),
      geID(),
      geName(),
      geBiotype(),
      geIDCanonical(),
      nTr(0),
      nGe(0),
      geStr(),
      trS(nullptr),
      trE(nullptr),
      trEmax(nullptr),
      nEx(0),
      trExN(nullptr),
      trExI(nullptr),
      trStr(nullptr),
      exSE(nullptr),
      exLenCum(nullptr),
      trGene(nullptr),
      trLen(nullptr),
      quants(nullptr),
      P(Pin),
      ownsData_(true)
{
    exG.nEx=0;
    exG.s=nullptr;
    exG.e=nullptr;
    exG.eMax=nullptr;
    exG.str=nullptr;
    exG.g=nullptr;
    exG.t=nullptr;

    geneFull.s=nullptr;
    geneFull.e=nullptr;
    geneFull.eMax=nullptr;
    geneFull.str=nullptr;
    geneFull.g=nullptr;

    if (!P.quant.yes)
        return;

    if (!P.pGe.transform.outQuant) {//standard
        trInfoDir = P.pGe.sjdbGTFfile=="-" ? P.pGe.gDir : P.sjdbInsert.outDir; //if GTF file is given at the mapping stage, it's always used for transcript info
    } else {//transformed genome
        trInfoDir = P.pGeOut.gDir;
    };

    ifstream &geStream = ifstrOpen(trInfoDir+"/geneInfo.tab", ERROR_OUT, "SOLUTION: utilize --sjdbGTFfile /path/to/annotations.gtf option at the genome generation step or mapping step", P);
    geStream >> nGe;
    geID.resize(nGe);
    geName.resize(nGe);
    geBiotype.resize(nGe);
    geStream.ignore(999,'\n');
    for (uint ii=0;ii<nGe;ii++) {
        string line1;
        getline(geStream,line1);
        istringstream stream1(line1);
        stream1 >> geID[ii] >> geName[ii] >> geBiotype[ii];
    };
    geStream.close();
    geStr.assign(nGe, 0);

    // Pre-compute canonical gene IDs for ZG tags. Some references include placeholder
    // entries (e.g. "MissingGeneType") where gene_id matches gene_name. Resolve those
    // back to the canonical ID so ZG only emits stable identifiers.
    geIDCanonical = geID;
    std::unordered_map<string, string> canonicalByName;
    canonicalByName.reserve(nGe);

    for (uint ii=0; ii<nGe; ii++) {
        const string &name = geName[ii];
        const string &biotype = geBiotype[ii];
        if (!name.empty() && biotype != "MissingGeneType") {
            // Keep the first canonical ID we encounter for each gene symbol.
            if (canonicalByName.find(name) == canonicalByName.end()) {
                canonicalByName.emplace(name, geID[ii]);
            }
        }
    }

    if (!canonicalByName.empty()) {
        for (uint ii=0; ii<nGe; ii++) {
            const string &name = geName[ii];
            const string &biotype = geBiotype[ii];
            if (biotype == "MissingGeneType" && !name.empty()) {
                auto it = canonicalByName.find(name);
                if (it != canonicalByName.end()) {
                    geIDCanonical[ii] = it->second;
                }
            }
        }
    }

    if ( P.quant.trSAM.yes || P.quant.transcriptVB.yes || P.quant.gene.yes ||
         P.quant.geneFull_Ex50pAS.yes || P.quant.slam.yes ||
         (P.pSolo.crMultimapRescue && P.quant.geneFull.yes) ) {//load exon-transcript structures
        //load tr and ex info
        ifstream & trinfo = ifstrOpen(trInfoDir+"/transcriptInfo.tab", ERROR_OUT, "SOLUTION: utilize --sjdbGTFfile /path/to/annotantions.gtf option at the genome generation step or mapping step",P);
        trinfo >> nTr;
        trS=new uint [nTr];
        trE=new uint [nTr];
        trEmax=new uint [nTr];
        trExI=new uint32 [nTr];
        trExN=new uint16 [nTr];
        trStr=new uint8 [nTr];
        trID.resize(nTr);
        trGene=new uint32 [nTr];
        trLen=new uint32 [nTr];
        
        for (uint32 itr=0; itr<nTr; itr++) {
            uint16 str1;
            trinfo >> trID[itr] >> trS[itr] >> trE[itr] >> trEmax[itr] >> str1 >> trExN[itr] >> trExI[itr] >> trGene[itr];
            trStr[itr]=str1;
            if (trGene[itr] < nGe && geStr[trGene[itr]] == 0) {
                geStr[trGene[itr]] = trStr[itr];
            }

            if (!trinfo.good()) {
                ostringstream errOut;
                errOut <<"EXITING because of FATAL GENOME INDEX FILE error: transcriptInfo.tab is corrupt, or is incompatible with the current STAR version\n";
                errOut <<"SOLUTION: re-generate genome index";
                exitWithError(errOut.str(),std::cerr, P.inOut->logMain, EXIT_CODE_GENOME_FILES, P);
            };

        };
        P.inOut->logMain << "Loaded transcript database, nTr="<<nTr<<endl;
        trinfo.close();

        ifstream & exinfo = ifstrOpen(trInfoDir+"/exonInfo.tab", ERROR_OUT, "SOLUTION: utilize --sjdbGTFfile /path/to/annotantions.gtf option at the genome generation step or mapping step", P);
        exinfo >> nEx;
        exSE = new uint32 [2*nEx];
        exLenCum = new uint32 [nEx];
        for (uint32 iex=0; iex<nEx; iex++) {
            exinfo >> exSE[2*iex] >> exSE[2*iex+1] >> exLenCum[iex]; //reading all elements one after another
        };
        for (uint32 ii=0;ii<nTr;ii++) {
            uint32 iex1=trExI[ii]+trExN[ii]-1; //last exon of the transcript
            trLen[ii]=exLenCum[iex1]+exSE[2*iex1+1]-exSE[2*iex1]+1;
        };
        
        P.inOut->logMain << "Loaded exon database, nEx="<<nEx<<endl;
        exinfo.close();
    };
    //load exon-gene structures
    if ( P.quant.geCount.yes ) {
        ifstream & exinfo = ifstrOpen(trInfoDir+"/exonGeTrInfo.tab", ERROR_OUT, "SOLUTION: utilize --sjdbGTFfile /path/to/annotantions.gtf option at the genome generation step or mapping step", P);
        exinfo >> exG.nEx;
        exG.s=new uint64[exG.nEx];
        exG.e=new uint64[exG.nEx];
        exG.eMax=new uint64[exG.nEx];
        exG.str=new uint8[exG.nEx];
        exG.g=new uint32[exG.nEx];
        exG.t=new uint32[exG.nEx];
        for (uint ii=0;ii<exG.nEx;ii++) {
            int str1;
            exinfo >> exG.s[ii] >> exG.e[ii] >> str1 >> exG.g[ii] >> exG.t[ii];
            exG.str[ii] = (uint8) str1;
        };
        exinfo.close();
        //calculate eMax
        exG.eMax[0]=exG.e[0];
        for (uint iex=1;iex<exG.nEx;iex++) {
            exG.eMax[iex]=max(exG.eMax[iex-1],exG.e[iex]);
        };
    };

    if ( P.quant.geneFull.yes || P.quant.geneFull_ExonOverIntron.yes || P.quant.slam.yes ||
         (P.quant.geneFull_Ex50pAS.yes && (P.pSolo.crMultimapRescue || P.pSolo.pipseqGeneEndRule != 0)) ) {
        ifstream & exinfo = ifstrOpen(trInfoDir+"/exonGeTrInfo.tab", ERROR_OUT, "SOLUTION: utilize --sjdbGTFfile /path/to/annotantions.gtf option at the genome generation step or mapping step", P);
        exinfo >> exG.nEx;

        geneFull.s=new uint64[nGe];
        geneFull.e=new uint64[nGe];
        geneFull.eMax=new uint64[nGe];
        geneFull.g=new uint32[nGe];
        geneFull.str=new uint8[nGe];

        for (uint ig=0;ig<nGe;ig++) {
            geneFull.s[ig]=-1;//largest uint64
            geneFull.e[ig]=0;
        };

        for (uint ii=0;ii<exG.nEx;ii++) {
            uint64 s1,e1,str1,g1,t1;
            exinfo >> s1 >> e1 >> str1 >> g1 >> t1;
            geneFull.s[g1]=min(geneFull.s[g1],s1);
            geneFull.e[g1]=max(geneFull.e[g1],e1);
            geneFull.str[g1] = (uint8) str1;
            if (g1 < geStr.size()) {
                geStr[g1] = (uint8) str1;
            }
        };
        exinfo.close();

        uint64 *gF=new uint64 [4*nGe];
        for (uint ii=0;ii<nGe;ii++) {
            gF[4*ii]   = geneFull.s[ii];
            gF[4*ii+1] = geneFull.e[ii];
            gF[4*ii+2] = geneFull.str[ii];
            gF[4*ii+3] = ii;
        };

        qsort((void*) gF, nGe, sizeof(uint64)*4, funCompareArrays<uint64,2>);

        for (uint ii=0;ii<nGe;ii++) {
            geneFull.s[ii]   = gF[4*ii];
            geneFull.e[ii]   = gF[4*ii+1];
            geneFull.str[ii] = gF[4*ii+2];
            geneFull.g[ii]   = gF[4*ii+3];
        };
        delete[] gF;

        //calculate eMax
        geneFull.eMax[0]=geneFull.e[0];
        for (uint iex=1;iex<nGe;iex++) {
            geneFull.eMax[iex]=max(geneFull.eMax[iex-1],geneFull.e[iex]);
        };
    };

};

void Transcriptome::quantsAllocate() {
    if ( P.quant.geCount.yes ) {
        quants = new Quantifications (nGe);
    };
};

Transcriptome::~Transcriptome()
{
    delete quants;
    quants=nullptr;

    if (!ownsData_) {
        return;
    }

    delete[] trS;
    delete[] trE;
    delete[] trEmax;
    delete[] trExN;
    delete[] trExI;
    delete[] trStr;
    delete[] exSE;
    delete[] exLenCum;
    delete[] trGene;
    delete[] trLen;

    delete[] exG.s;
    delete[] exG.e;
    delete[] exG.eMax;
    delete[] exG.str;
    delete[] exG.g;
    delete[] exG.t;

    delete[] geneFull.s;
    delete[] geneFull.e;
    delete[] geneFull.eMax;
    delete[] geneFull.str;
    delete[] geneFull.g;

    trS=nullptr;
    trE=nullptr;
    trEmax=nullptr;
    trExN=nullptr;
    trExI=nullptr;
    trStr=nullptr;
    exSE=nullptr;
    exLenCum=nullptr;
    trGene=nullptr;
    trLen=nullptr;

    exG.s=nullptr;
    exG.e=nullptr;
    exG.eMax=nullptr;
    exG.str=nullptr;
    exG.g=nullptr;
    exG.t=nullptr;

    geneFull.s=nullptr;
    geneFull.e=nullptr;
    geneFull.eMax=nullptr;
    geneFull.str=nullptr;
    geneFull.g=nullptr;
}

void Transcriptome::quantsOutput() {
    ofstream qOut(P.quant.geCount.outFile);
    qOut << "N_unmapped";
    for (int itype=0; itype<quants->geneCounts.nType; itype++) {
        qOut << "\t" <<g_statsAll.unmappedMismatch + g_statsAll.unmappedShort + g_statsAll.unmappedOther + g_statsAll.unmappedMulti;
    };
    qOut << "\n";

    qOut << "N_multimapping";
    for (int itype=0; itype<quants->geneCounts.nType; itype++){
        qOut << "\t" <<quants->geneCounts.cMulti;
    };
    qOut << "\n";

    qOut << "N_noFeature";
    for (int itype=0; itype<quants->geneCounts.nType; itype++){
        qOut << "\t" <<quants->geneCounts.cNone[itype];
    };
    qOut << "\n";

    qOut << "N_ambiguous";
    for (int itype=0; itype<quants->geneCounts.nType; itype++) {
        qOut << "\t" <<quants->geneCounts.cAmbig[itype];
    };
    qOut << "\n";

    for (uint32 ig=0; ig<nGe; ig++) {
        qOut << geID[ig];
        for (int itype=0; itype<quants->geneCounts.nType; itype++) {
            qOut << "\t" <<quants->geneCounts.gCount[itype][ig];
        };
        qOut << "\n";
    };
    qOut.close();
};
