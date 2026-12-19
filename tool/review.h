#pragma once
// Look for other units ending in the interior of this sequence with
// incompatible flanks. Keep track of true ends when indexing a long unit
// as two pieces. The two artificial boundaries cannot indicate a branch.
vector<string> review(vector<string>& seq,int minimum) {
    enum Side { first=1,last=2,both=3 };
    struct Location { U id; Side side; };
    vector<string> ends;
    vector<Location> source;
    const int reach=500;
    for(U i=0;i<seq.size();i++) {
        auto& s=seq[i];
        if(s.size()<260) continue;
        if(s.size()<=2*reach) {
            ends.push_back(s);
            source.push_back({i,both});
        } else {
            ends.push_back(s.substr(0,reach));
            ends.push_back(s.substr(s.size()-reach));
            source.push_back({i,first});
            source.push_back({i,last});
        }
    }
    vector<vector<int>> cuts(seq.size());
    Index idx(ends,19);
    #pragma omp parallel
    {
        Scratch scratch;
        vector<int> sites;
        #pragma omp for schedule(dynamic,16)
        for(U i=0;i<seq.size();i++) {
            auto& s=seq[i];
            int m=s.size();
            if(m<minimum) continue;
            scratch.align(s,UINT32_MAX,ends,idx);
            sites.clear();
            for(auto [l,r,q,d]:scratch.spans) {
                auto [alt,side]=source[q/2];
                if(i==alt || r-l<36 || l<60 || r+60>m) continue;
                int a=l+d,b=(int)ends[q/2].size()-r-d;
                if((a>=130 && b<=8 && (side&(q&1?first:last))) ||
                   (b>=130 && a<=8 && (side&(q&1?last:first))))
                    sites.push_back((l+r)/2);
            }
            sort(sites.begin(),sites.end());
            int prev=0;
            for(int p:sites) if(p>=prev+200 && p+200<=m) {
                cuts[i].push_back(p);
                prev=p;
            }
        }
    }
    vector<string> out;
    int splits=0;
    for(U i=0;i<seq.size();i++) {
        if(seq[i].size()<(size_t)minimum) continue;
        if(cuts[i].empty()) out.push_back(move(seq[i]));
        else {
            int pos=0;
            splits+=cuts[i].size();
            cuts[i].push_back(seq[i].size());
            for(auto end:cuts[i]) {
                if(end-pos>=minimum) out.push_back(seq[i].substr(pos,end-pos));
                pos=end;
            }
        }
    }
    cerr<<splits<<" branch splits\n";
    return out;
}
