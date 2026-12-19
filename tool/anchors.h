#pragma once
// A read's anchors are minima of hashes of canonical words. Reporting each
// selected position only once keeps long exact matches cheap to index.
constexpr int K=21;
template<class Visit>
inline void anchors(const string& s, int window, Visit visit) {
    const int n=s.size();
    if(n<K) return;
    window=min(window,n-K+1);
    W f=0,r=0,mask=(W(1)<<(2*K))-1;
    U keys[64];
    int low=-1,prev=-1;
    U key=~0u;
    for(int i=0;i<n;i++) {
        unsigned b=s[i]&3;
        f=(f*4+b)&mask;
        r=(r>>2)|(W(3-b)<<(2*K-2));
        if(i<K-1) continue;
        U h=(hashkey(min(f,r))&~1u)+(f>r);
        keys[i&63]=h;
        if(h<key || low==-1) key=h,low=i;
        else if(i-low>=window) {
            low=i-window+1; key=keys[low&63];
            for(int j=low+1;j<=i;j++)
                if(keys[j&63]<key) low=j,key=keys[j&63];
        }
        if(i>=K+window-2 && low!=prev) {
            visit(key>>1,low-K+1,int(key&1));
            prev=low;
        }
    }
}

// Digital normalization uses two hashes into one saturating counter array.
// Compute sparse words in parallel but update their counters in input order.
struct Sketch {
    U keys[24];
    int n=0;
    void make(const string& s) {
        n=0;
        anchors(s,34,[&](U h,int,int){
            if(n<24) keys[n++]=h;
        });
    }
};
struct DepthTable {
    vector<unsigned char> count;
    size_t seen=0;
    U mask=0;
    void grow() {
        if(count.empty())count.resize(1<<24);
        else {
            // The next two hash bits subdivide each old bin. Inherit
            // previous counts, then let the new bins evolve separately.
            size_t old=count.size();
            count.resize(old*4);
            for(int i=1;i<=3;i++)
                memcpy(count.data()+i*old,count.data(),old);
        }
        mask=count.size()-1;
    }
    bool retain(const Sketch& a,const Sketch& b) {
        if(seen==0 || seen==2000000 || seen==8000000)grow();
        ++seen;
        int common=0,n=0;
        for(auto sketch:{&a,&b}) for(int j=0;j<sketch->n;j++) {
            U key=sketch->keys[j];
            auto& x=count[key&mask];
            auto& y=count[hashkey(key)&mask];
            if(x>=25 && y>=25) common++;
            n++;
            if(x<25)++x;
            if(y<25)++y;
        }
        return !n || common*2<n;
    }
};
