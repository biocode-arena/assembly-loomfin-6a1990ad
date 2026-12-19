#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <fstream>
#include <sstream>
#include <filesystem>
#include <stdexcept>
#include <utility>
#include <numeric>
#include <memory>
#include <vector>
#include <string>
#include <omp.h>
using namespace std;

// Oriented IDs have the form 2 * index + strand. XOR 1 toggles
// direction. A sequence byte stores the base in its two low bits
// and bounded quality above. Quality 0 denotes an unknown base.
using U=uint32_t;
using W=uint64_t;
inline U hashkey(W x) {
    x^=x>>25;
    x*=0x9e3779b97f4a7c15ULL;
    return x>>32;
}
#include "anchors.h"
#include "reads.h"
inline char base(const vector<string>& s,U id,int p) {
    auto& r=s[id/2];
    return id&1?comp(r[r.size()-p-1]):r[p];
}
string oriented(const vector<string>& s,U id) {
    return id&1?rev(s[id/2]):s[id/2];
}
#include "polish.h"
#include "graph.h"
#include "join.h"
#include "pairs.h"
#include "review.h"
// Count bases outside the union of 21-base windows around ambiguous
// pileup positions. A cluster of variants masks its neighborhood once.
bool substantial(const string& s) {
    int clean=0,first=0;
    const int m=s.size();
    for(int j=0;j<m;j++) if(s[j]>=124 || s[j]<4) {
        clean+=max(0,j-K/2-first);
        first=j+K/2+1;
        if(clean>=1000) return true;
    }
    return clean+max(0,m-first)>=1000;
}

vector<string> assemble(Library& lib) {
    auto out=layout(lib.reads);
    cerr<<out.size()<<" units\n";
    // Only separate mates are needed for the second round of alignment.
    {
        vector<string> pending;
        pending.reserve(lib.mates.size());
        for(U& i:lib.mates) {
            pending.push_back(move(lib.reads[i]));
            i=pending.size()-1;
        }
        lib.reads.swap(pending);
    }
    connect(out,findLinks(out,330,16));
    extendPairs(lib,out);
    lib=Library{};
    auto result=review(out,500);
    // For a small or shallow sample with no such contig, keep the
    // 500-base drafts instead of discarding the entire assembly.
    if(any_of(result.begin(),result.end(),substantial))
        result.erase(remove_if(result.begin(),result.end(),
            [](const string& s){ return !substantial(s); }),result.end());
    return result;
}
int main(int argc,char** argv) try {
    if(argc!=4) throw runtime_error("usage: run.sh manifest.tsv out.fa threads");
    omp_set_dynamic(0);
    omp_set_num_threads(max(1,stoi(argv[3])));
    double start=omp_get_wtime();
    Library lib=load(argv[1]);
    cerr<<"loaded in "<<omp_get_wtime()-start<<" s\n";
    polish(lib);
    cerr<<"cleaned in "<<omp_get_wtime()-start<<" s\n";
    auto out=assemble(lib);
    ofstream fa(argv[2]);
    size_t id=0,total=0;
    for(auto& c:out) {
        fa<<">Loomfin_"<<++id<<" len="<<c.size()<<"\n";
        for (char& b:c) b=b<4?'N':"ACGT"[b&3];
        fa<<c<<"\n";
        total+=c.size();
    }
    fa.close();
    if (!fa) throw runtime_error("output write failed");
    cerr<<id<<" contigs, "<<total<<" bp, "<<omp_get_wtime()-start<<" s\n";
    return 0;
} catch (const exception& e) {
    cerr<<"loomfin: "<<e.what()<<"\n";
    return 1;
}
