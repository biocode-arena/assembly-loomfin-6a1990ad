#pragma once
// Map the mates left separate by the fragment merger back onto the ends
// of draft contigs. Coordinates are distances from each mate's 5' start
// to the contig end in its direction of travel.
struct EndMap {
    static constexpr int horizon=900;
    struct Part { U contig; int start,length; };
    struct Hit { U id=0; int dist=-1; };
    vector<Part> part;
    vector<string> context;
    explicit EndMap(const vector<string>& draft) {
        for(U i=0;i<draft.size();i++) {
            const auto& s=draft[i];
            int m=s.size();
            if(m<95) continue;
            part.push_back({i,0,m});
            if(m<=2*horizon) context.push_back(s);
            else {
                context.push_back(s.substr(0,horizon));
                part.push_back({i,m-horizon,m});
                context.push_back(s.substr(m-horizon));
            }
        }
    }
    Hit map(const string& s,Scratch& scratch,const Index& idx)const {
        int m=s.size();
        if(m<45) return {};
        scratch.align(s,UINT32_MAX,context,idx);
        int best=0,alt=0;
        Hit h;
        for(auto [l,r,q,d]:scratch.spans) {
            auto [i,a,n]=part[q/2];
            U id=2*i+(q&1);
            int dist=(q&1)?a+(int)context[q/2].size()-d:n-a-d;
            if(id==h.id && dist==h.dist)continue;
            int sc=r-l;
            if(sc>best) {
                alt=best;best=sc;
                h={id,dist};
            } else alt=max(alt,sc);
        }
        if(best<max(45,2*m/3) || best<alt+14 || h.dist>horizon+50)return {};
        return h;
    }
};
struct LinkEvidence {
    U a,b;
    int span,limit;
    bool operator<(const LinkEvidence& x) const {
        if(a!=x.a) return a<x.a;
        if(b!=x.b) return b<x.b;
        return span<x.span;
    }
};

void extendPairs(const Library& lib,vector<string>& seq) {
    const auto& mates=lib.mates;
    if(mates.empty())return;
    vector<EndMap::Hit> h(mates.size());
    {
        EndMap ends(seq);
        Index idx(ends.context,19);
        #pragma omp parallel
        {
            Scratch scratch;
            #pragma omp for schedule(dynamic,256)
            for(U j=0;j<mates.size();j++)
                h[j]=ends.map(lib.reads[mates[j]],scratch,idx);
        }
    }
    vector<int> sizes;
    vector<LinkEvidence> links;
    for(U j=0;j<h.size();j+=2) {
        auto x=h[j], y=h[j+1];
        if(x.dist<40 || y.dist<40)continue;
        if(x.id>y.id) swap(x,y);
        int d=x.dist+y.dist;
        if(x.id/2==y.id/2) {
            d-=seq[x.id/2].size();
            if(x.id!=y.id && d>80) sizes.push_back(d);
        } else links.push_back({x.id,y.id,d,min(x.dist,y.dist)-15});
    }
    if(sizes.size()<50) return;
    sort(sizes.begin(),sizes.end());
    int median=sizes[sizes.size()/2];
    int dev=max(25,sizes[3*sizes.size()/4]-sizes[sizes.size()/4]);
    int lo=max(50,min(median/2,median-2*dev));
    int hi=min(1600,median+3*dev);
    sort(links.begin(),links.end());
    cerr<<sizes.size()<<" internal pairs, median "<<median<<", IQR "<<dev<<", "<<links.size()<<" external pairs\n";
    vector<Join> best(seq.size()*2);
    vector<int> alt(best.size());
    auto offer=[&](U u,Join c) {
        auto& b=best[u];
        if(c.score>b.score) {alt[u]=b.score; b=c;}
        else alt[u]=max(alt[u],c.score);
    };
    for(size_t i=0,j;i<links.size();i=j) {
        auto [a,b,span,limit]=links[i];
        j=i+1;
        while(j<links.size() && links[j].a==a && links[j].b==b) j++;
        const int m=seq[a/2].size(),n=seq[b/2].size();
        int ub=min({m-12,n-12,700,links[j-1].span-lo});
        int bestscore=0,overlap=0;
        for(int l=max(8,span-hi);l<=ub;l++) {
            int penalty=0;
            for(int k=0;k<l;k++) {
                int x=base(seq,a,m-l+k),y=base(seq,b^1,k);
                if((x^y)&3) {
                    penalty+=min(x,y)>=88?14:6;
                    if(penalty*7>l)break;
                }
            }
            if(penalty*7>l)continue;
            int count=0;
            for(size_t k=i;k<j;k++) {
                auto& ev=links[k];
                if(ev.span>=l+lo && ev.span<=l+hi && l<=ev.limit) ++count;
            }
            if(count<1 || (count<2 && penalty>0))continue;
            int score=l-penalty+min(10,count)*50;
            if(score>bestscore)bestscore=score,overlap=l;
        }
        if(overlap>0) {
            offer(a^1,{b^1,bestscore,overlap,0});
            offer(b^1,{a^1,bestscore,overlap,0});
        }
    }
    for(U i=0;i<best.size();i++)if(alt[i] && alt[i]+25>=best[i].score)best[i]={};
    connect(seq,best);
}
