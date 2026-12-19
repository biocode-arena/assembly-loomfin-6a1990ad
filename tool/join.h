#pragma once
// End realignment. Index both ends facing into the unit. When two such
// strings match on opposite strands, an anchor at p and one at q imply
// a proposed overlap p + q + K, before clipping unsupported tails.
struct Join {
    U dest=0;
    int score=0, span=0, trim=0;
};

inline Join verifyEnd(const string& a,const string& b,int len,U dest) {
    int run=0,start=0,l=0,r=0,score=0;
    for(int j=0;j<len;j++) {
        int x=comp(a[len-j-1]),y=b[j];
        run+=((x^y)&3)?(min(x,y)<84?-6:-15):1;
        if(run<0) start=j+1,run=0;
        if(run>score) score=run,l=start,r=j+1;
    }
    int clip=l+len-r;
    if(min(l,len-r)>1 || score<r-l-17 || (score<r-l-7 && clip>8))return {};
    if(clip>130 || score<21+clip/4 || score*3<2*(r-l)) return {};
    if(clip>6 && score<32) return {};
    if(score<r-l && score<34) return {};
    return {dest,score-clip/5,len,len-r};
}

struct TipTable {
    static constexpr int shortK=16;
    vector<U> head,next,key;
    U mask;
    explicit TipTable(const vector<string>& tips) {
        mask=65536;
        while(mask<tips.size()) mask*=2;
        head.assign(mask--,UINT32_MAX);
        next.resize(tips.size());
        key.resize(tips.size());
        for(U i=0;i<tips.size();i++) {
            if(tips[i].size()<shortK) continue;
            U z=0;
            for(int j=0;j<shortK;j++)z=z*4+(tips[i][j]&3);
            key[i]=z;
            U& v=head[hashkey(z)&mask];
            next[i]=v;v=i;
        }
    }
    template<class F> void find(const string& x,int low,F visit)const {
        U h=0;
        for(int j=0;j<min<int>(38,x.size());j++) {
            h=(h>>2)|(U(comp(x[j])&3)<<30);
            if(j+1<low) continue;
            int rep=0;
            for(U k=head[hashkey(h)&mask];k!=UINT32_MAX && rep<128;k=next[k],rep++)
                if(key[k]==h) visit(k,j+1);
        }
    }
};

vector<Join> findLinks(const vector<string>& seq,int width,int low) {
    U n=seq.size()*2;
    vector<string> tips(n);
    #pragma omp parallel for
    for(U i=0;i<n;i++) {
        auto& s=seq[i/2];
        auto& t=tips[i];
        int k=min<int>(s.size(),width);
        if(i&1) {t=s.substr(s.size()-k);flip(t);}
        else t=s.substr(0,k);
    }
    TipTable tiny(tips);
    // For a short unit the two tips are reverse complements. Index the
    // forward one and reflect its seed coordinates for reverse lookups.
    Index idx(tips,12,width);
    vector<Join> best(n);
    #pragma omp parallel
    {
        vector<pair<U,int>> proposals;
        #pragma omp for schedule(dynamic,128)
        for(U i=0;i<n;i++) {
            proposals.clear();
            auto& a=tips[i];
            auto offer=[&](U q,int l) {
                if(q/2!=i/2 && l<=(int)min(a.size(),tips[q].size()) &&
                   l+5<(int)min(seq[i/2].size(),seq[q/2].size()))
                    proposals.emplace_back(q,l);
            };
            anchors(a,idx.window,[&](U h,int p,int d){
                idx.lookup(h,[&](Seed e){
                    U q=e.id/2;
                    if((e.id^d)&1) offer(q,p+K+e.pos);
                    else if((int)tips[q].size()<width) offer(q^1,p+tips[q].size()-e.pos);
                });
            });
            tiny.find(a,low,offer);
            if(proposals.empty()) continue;
            sort(proposals.begin(),proposals.end());
            proposals.erase(unique(proposals.begin(),proposals.end()),proposals.end());
            Join winner{};
            int alt=0;
            int weak=0;
            for(auto [q,l]:proposals) {
                auto& b=tips[q];
                Join c;
                if(l<28) {
                    if(l<low) continue;
                    bool ok=true;
                    for(int j=0;j<l;j++) if((comp(a[l-1-j])^b[j])&3) {ok=false;break;}
                    if(!ok) continue;
                    c={q,l,l,0};
                } else c=verifyEnd(a,b,l,q);
                if(!c.score) continue;
                int bad=0;
                for(int j=0;j<min<int>(l+35,a.size());j++) bad+=a[j]>=124;
                if(bad>=5 && bad*25>=l)continue;
                weak++;
                if(c.score>winner.score) {alt=winner.score;winner=c;}
                else alt=max(alt,c.score);
            }
            if(weak==1 || winner.score>=alt+12) best[i]=winner;
        }
    }
    return best;
}

void connect(vector<string>& seq,const vector<Join>& links) {
    U n=seq.size()*2;
    vector<char> used(n/2);
    auto good=[&](U i) {
        auto e=links[i];
        auto f=links[e.dest];
        return e.score && f.score && f.dest==i && f.span==e.span;
    };
    vector<string> out;
    for(int pass=0;pass<2;pass++) for(U i=0;i<n;i++) {
        if(used[i/2] || (!pass && good(i))) continue;
        auto s=move(seq[i/2]);
        if(i&1) flip(s);
        U id=i;
        used[id/2]=1;
        int avail=s.size();
        while(good(id^1)) {
            auto e=links[id^1];
            U q=e.dest;
            if(used[q/2] || avail<e.trim || (int)s.size()<e.span) break;
            used[q/2]=1;
            auto t=move(seq[q/2]);
            if(q&1) flip(t);
            int off=e.span-e.trim;
            avail=t.size()-off;
            s.resize(s.size()-e.trim);
            s.append(t,off,string::npos);
            id=q;
        }
        out.push_back(move(s));
    }
    cerr<<seq.size()-out.size()<<" end joins\n";
    seq.swap(out);
}
