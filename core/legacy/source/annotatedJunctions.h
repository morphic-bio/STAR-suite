#ifndef CODE_annotatedJunctions
#define CODE_annotatedJunctions

#include <fstream>
#include <string>

// Genome generation lists the junctions of its annotation in
// sjdbList.fromGTF.out.tab, and writes sjdbInfo.txt (number of junctions,
// overhang) only when it inserts junctions into the genome.

inline bool genomeDirListsAnnotatedJunctions(const std::string &genomeDir)
{
    std::ifstream list((genomeDir+"/sjdbList.fromGTF.out.tab").c_str());
    std::string line;
    return static_cast<bool>(std::getline(list,line)) && !line.empty();
}

// True if the annotation has junctions and the genome holds none.
inline bool genomeDirMissesAnnotatedJunctions(const std::string &genomeDir)
{
    unsigned long long inserted=0;
    std::ifstream info((genomeDir+"/sjdbInfo.txt").c_str());
    if (info >> inserted && inserted>0)
        return false;
    return genomeDirListsAnnotatedJunctions(genomeDir);
}

#endif
