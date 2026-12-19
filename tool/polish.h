#pragma once
struct Seed {
    U id;
    uint16_t pos,tag;
};
struct Index {
    static const int B=256;
    U mask;
    vector<U> first;
    unique_ptr<Seed[]> value;
    size_t size=0;
    // During indexing the read number is relative to a 64K-read block.
    // The low bit of the hash field stores strand until the final scatter.
    struct Entry { U loc,hash; };
    int window;
    Index(const vector<string>& reads,int w,int pairedTips=0):window(w) {
        U blocks=max<U>(omp_get_max_threads(),(reads.size()+65535)/65536);
        U stride=(reads.size()+blocks-1)/blocks;
        vector<array<vector<Entry>,B>> work(blocks);
        #pragma omp parallel for schedule(dynamic,1)
        for(U k=0;k<blocks;k++) {
            auto& buf=work[k];
            U start=k*stride, end=min<U>(reads.size(),start+stride);
            size_t words=0;
            for(U i=start;i<end;i++) {
                if((i&1) && (int)reads[i].size()<pairedTips) continue;
                if(reads[i].size()>=K)words+=reads[i].size()-K+1;
            }
            size_t reserve=words*23/(10*B*(w+1));
            for(auto& v:buf)v.reserve(reserve);
            for(U i=start;i<end;i++) {
                if((i&1) && (int)reads[i].size()<pairedTips) continue;
                anchors(reads[i],w,[&](U h,int p,int d){
                    buf[h&(B-1)].push_back({((i-start)<<16)|U(p),h*2+U(d)});
                });
            }
        }
        W count=0;
        array<W,B+1> cuts;
        for (int b=0;b<B;b++) {
            cuts[b]=count;
            for(auto& t:work) count+=t[b].size();
        }
        cuts[B]=count;
        if(count>=UINT32_MAX) throw runtime_error("too many minimizers");
        mask=65536;
        while(mask<count/3) mask*=2;
        first.resize(size_t(mask)+B);
        size=count;
        value.reset(new Seed[size]);
        mask--;
        #pragma omp parallel for schedule(dynamic,1)
        for(int b=0;b<B;b++){
            U root=b*((mask+1)/B+1),bins=(mask+1)/B;
            auto span=first.data()+root;
            for(auto& t:work)
                for(auto e:t[b]) ++span[((e.hash>>1)&mask)/B];
            U cur=cuts[b];
            for(U j=0;j<bins;j++) {
                U tmp=span[j];span[j]=cur;cur+=tmp;
            }
            span[bins]=cur;
            for(U k=0;k<blocks;k++) {
                auto& bucket=work[k][b];
                for(auto e:bucket) {
                    U h=e.hash>>1, i=k*stride+(e.loc>>16);
                    value[span[(h&mask)/B]++]={i*2+(e.hash&1),uint16_t(e.loc),uint16_t(h>>15)};
                }
                vector<Entry>().swap(bucket);
            }
            for(U j=bins;j>0;--j)span[j]=span[j-1];
            span[0]=cuts[b];
        }
    }
    template<class F> inline void lookup(U h,F visit) const {
        U root=(h&(B-1))*((mask+1)/B+1);
        U j=root+(h&mask)/B;
        U begin=first[j],end=first[j+1];
        if(end-begin>300) return;
        for(U p=begin;p<end;p++) if(value[p].tag==uint16_t(h>>15)) visit(value[p]);
    }
};

struct Span {
    int start,stop; // half open interval on the query
    U id;
    int delta;
};
struct Vote {
    int count[4]={}, depth=0;
    int left=0,right=0;
};

struct Scratch {
    vector<Span> spans;
    vector<Vote> votes;
    vector<int> depth;
    vector<int> events;
    // A small direct-mapped cache avoids re-extending a matching diagonal
    // at successive minimizers. Cache collisions can cause redundant votes.
    struct Last {U id; int delta,stop;};
    Last covered[512];
    void align(const string& x,U i,const vector<string>& reads,const Index& idx) {
        int m=x.size();
        spans.clear();
        memset(covered,255,sizeof covered);
        anchors(x,idx.window,[&](U key,int p,int d){
            idx.lookup(key,[&](Seed seed){
                U q=seed.id^d;
                if(q/2==i) return;
                auto& s=reads[q/2];
                int n=s.size();
                int delta=(q&1?n-K-seed.pos:seed.pos)-p;
                auto& last=covered[(q*379+delta)&511];
                if(last.id==q && last.delta==delta && last.stop>=p+K) return;
                int start=max(0,-delta),end=min(m,n-delta);
                auto eq=[&](int j) {
                    return !((x[j]^base(reads,q,j+delta))&3);
                };
                for(int j=0;j<K;j++) if(!eq(p+j))return;
                // Extend while the latest run's match surplus remains
                // close to its best value. Mismatches cost five matches.
                int l=p,r=p+K,drop=0;
                for(int j=p-1;j>=start;j--) {
                    if(eq(j)) {
                        if(drop>0) --drop;
                        if(!drop) l=j;
                    } else if((drop+=5)>=9) break;
                }
                drop=0;
                for(int j=p+K;j<end;j++) {
                    if(eq(j)) {
                        if(drop>0) --drop;
                        if(!drop) r=j+1;
                    } else if((drop+=5)>=9) break;
                }
                last={q,delta,r};
                if(r-l>=24) spans.push_back({l,r,q,delta});
            });
        });
    }
    // Return the most reliable interval and correct bases using pileup.
    string polish(U i,const vector<string>& reads,const Index& idx) {
        auto& x=reads[i];
        const int m=x.size();
        align(x,i,reads,idx);
        if(spans.empty()) {
            string y=x;
            for(char& c:y) if(c>=124)c-=4;
            return y;
        }
        votes.assign(m+1,Vote{});
        depth.assign(m+1,0);
        events.clear();
        for(auto [l,r,q,d]:spans) {
            int n=reads[q/2].size();
            if(l>=3 && l+d>=3 && r-l>=24) {
                votes[l].left++;events.push_back(l);
            }
            if(r+3<=m && r+d+3<=n && r-l>=24) {
                votes[r].right++;events.push_back(r);
            }
            // Only a match extending at least ten bases on both sides
            // of a candidate cut counts as a bridge.
            depth[l+10]++;
            depth[r-9]--;
            for(int j=l;j<r;j++) {
                unsigned c=base(reads,q,j+d);
                Vote& v=votes[j];
                v.count[c&3]+=5+(c>>2);v.depth++;
            }
        }
        int lo=0,hi=m;
        if(!events.empty()) {
            partial_sum(depth.begin(),depth.end(),depth.begin());
            int start=0,best=-1;
            lo=hi=0;
            auto offer=[&](int a,int b){
                if(b-a<32) return;
                int score=b-a;
                for(int j=a;j<b;j++) score+=2*(votes[j].depth>0);
                if(score>best) lo=a,hi=b,best=score;
            };
            sort(events.begin(),events.end());
            for(int p:events) {
                if(p<=start || depth[p]>0) continue;
                int left=0,right=0;
                for(int j=max(p-6,0);j<=min(p+6,m);j++) {
                    left+=votes[j].left; right+=votes[j].right;
                }
                if(!(left && right) && left+right==1 && p>32 && p+32<m) continue;
                int cut=p;
                if(left && right) {
                    while(cut<m && !votes[cut].left && cut-p<7) ++cut;
                }
                offer(start,p);
                start=cut;
            }
            offer(start,m);
        }
        if(hi-lo<32)lo=0,hi=m;
        string y=x.substr(lo,hi-lo);
        for(int j=lo;j<hi;j++) {
            auto& v=votes[j];
            int orig=x[j]&3;
            int q=x[j]>>2;
            int top=orig;
            v.count[orig]+=5+q;
            for(int b=0;b<4;b++)
                if(v.count[b]>v.count[top]) top=b;
            // Preserve an allele if another fragment agrees with it.
            if(top!=orig && v.count[orig]<=q+5 &&
               (q<=24 || v.count[top]>=104) && v.count[top]*5>v.count[orig]*8)
                y[j-lo]=top+4*min(31,v.count[top]-v.count[orig]);
            char& b=y[j-lo];
            int opp=0;
            for(int h=0;h<4;h++) if(h!=(b&3)) opp=max(opp,v.count[h]);
            // After polishing, quality 31 is reserved for a branch or
            // strong conflicting allele. Its two base bits stay intact.
            if(b>=124) b-=4;
            if((opp>=62 && opp*6>=v.count[b&3]) ||
               (max(v.left,v.right)>=2 && max(v.left,v.right)*4>=v.depth))
                b=124+(b&3);
        }
        return y;
    }
};
void polish(Library& lib) {
    auto& reads=lib.reads;
    const int n=reads.size();
    Index idx(reads,27);
    cerr<<idx.size<<" anchors\n";
    vector<string> fixed(n);
    long long edits=0,trimmed=0,bases=0;
    #pragma omp parallel reduction(+:edits,trimmed,bases)
    {
        Scratch scratch;
        #pragma omp for schedule(dynamic,128)
        for(int i=0;i<n;i++) {
            fixed[i]=scratch.polish(i,reads,idx);
            bases+=reads[i].size();
            trimmed+=reads[i].size()-fixed[i].size();
            if(fixed[i].size()!=reads[i].size()) ++edits;
            else for(U j=0;j<fixed[i].size();j++) if((fixed[i][j]^reads[i][j])&3){
                ++edits;
                break;
            }
        }
    }
    fixed.swap(reads);
    cerr<<edits<<" revised, "<<trimmed<<" / "<<bases<<" trimmed\n";
}
