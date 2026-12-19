#pragma once
// Compare ungapped overlaps, penalizing well-supported disagreement more
// than disagreement at low-quality bases. A zero score rejects the edge.
inline int match(const string& a,int p,const vector<string>& reads,U v,int len) {
    int bad=0,cost=0;
    for(int j=0;j<len;j++) {
        int x=a[p+j],y=base(reads,v,j);
        if((x^y)&3) {
            ++bad;
            cost+=min(x,y)>=100?100:9;
            if(bad>len/50+1 || cost>len/5+6) return 0;
        }
    }
    return len-cost;
}

struct Edge {U to; uint16_t len,score;};
struct Prefix {
    U id;
    uint16_t offset,tag;
};
// Build a hash index of just the first minimizer on each oriented read.
// Lookups are streamed over the entire other read.
class PrefixIndex {
    vector<U> bins;
    vector<Prefix> data;
    U mask;
    static constexpr int width=6;
public:
    PrefixIndex(const vector<string>& reads) {
        U n=reads.size()*2;
        U size=65536;
        while(size<n) size*=2;
        mask=size-1;
        bins.resize(size_t(size)+1);
        vector<pair<U,int>> key(n);
        #pragma omp parallel for schedule(static)
        for(U i=0;i<n;i++) {
            if(reads[i/2].size()<K+width-1) continue;
            string a(K+width-1,0);
            for(int j=0;j<K+width-1;j++) a[j]=base(reads,i,j);
            anchors(a,width,[&](U h,int p,int dir){key[i]={h*2+(U)dir,p+1};});
        }
        for(auto [h,p]:key) if(p) bins[h&mask]++;
        partial_sum(bins.begin(),bins.end(),bins.begin());
        data.resize(bins.back());
        for(U i=n;i>0;) {
            auto [h,p]=key[--i];
            if(p) data[--bins[h&mask]]={i,uint16_t(p-1),uint16_t(h>>16)};
        }
    }
    template<class F> void scan(const string& a,F visit) const {
        anchors(a,width,[&](U h,int p,int dir) {
            U z=h*2+dir,bin=z&mask;
            if (bins[bin+1]-bins[bin]>300) return;
            for(U j=bins[bin];j<bins[bin+1];j++) {
                Prefix e=data[j];
                if (e.tag==(z>>16) && p>=e.offset) visit(e.id,p-e.offset);
            }
        });
    }
};

vector<string> layout(const vector<string>& s) {
    U n=s.size()*2;
    vector<unsigned char> used(n/2);
    vector<Edge> best(n,Edge{n,0,0});
    // Independent blocks amortize allocation. Store dovetails in flat
    // adjacency lists. A containment only needs a flag on the shorter read.
    constexpr U block=1024;
    vector<vector<Edge>> edges((n+block-1)/block);
    vector<U> stop(n);
    {
        PrefixIndex dict(s);
        #pragma omp parallel for schedule(dynamic,1)
        for(U j=0;j<edges.size();j++) {
            auto& list=edges[j];
            list.reserve(block*2);
            for(U i=j*block;i<min(n,(j+1)*block);i++) {
                string a=oriented(s,i);
                dict.scan(a,[&](U q,int p) {
                    if(q/2==i/2) return;
                    int l=min((int)a.size()-p,(int)s[q/2].size());
                    int score=match(a,p,s,q,l);
                    if(!score)return;
                    if(l==(int)s[q/2].size()) {
                        if(l<(int)a.size() || i/2<q/2) {
                            #pragma omp atomic write
                            used[q/2]=1;
                        }
                    } else if(p>0) {
                        list.push_back({q,uint16_t(l),uint16_t(score)});
                    }
                });
                stop[i]=list.size();
            }
        }
    }
    auto prefer=[&](U u,U v,uint16_t l,uint16_t c){
        auto& b=best[u];
        if(c>b.score || (c==b.score && (l>b.len || (l==b.len && v<b.to)))) b={v,l,c};
    };
    for(U j=0;j<edges.size();j++) {
        auto& list=edges[j];
        U from=0;
        for(U i=j*block;i<min(n,(j+1)*block);i++) {
            if(!used[i/2]) for(U k=from;k<stop[i];k++) {
                auto [q,l,c]=list[k];
                if(!used[q/2]) {
                    prefer(i,q,l,c);
                    prefer(q^1,i^1,l,c);
                }
            }
            from=stop[i];
        }
        vector<Edge>().swap(list);
    }
    vector<U>().swap(stop);
    vector<string> out;
    auto next=[&](U i){U q=best[i].to;return q<n && best[q^1].to==(i^1)?q:n;};
    // Traverse paths from their free ends, then any remaining cycles.
    for (int pass=0;pass<2;pass++) for (U i=0;i<n;i++) {
        if (used[i/2] || (!pass && next(i^1)!=n)) continue;
        U u=i;
        string c=oriented(s,i);
        while(true) {
            used[u/2]=true;
            U v=next(u);
            if (v==n || used[v/2]) break;
            int overlap=best[u].len;
            int p=c.size()-overlap;
            auto b=oriented(s,v);
            for(int j=0;j<overlap;j++) if((b[j]>>2)>(c[p+j]>>2)) c[p+j]=b[j];
            c.append(b,overlap,string::npos);
            u=v;
        }
        out.push_back(move(c));
    }
    return out;
}
