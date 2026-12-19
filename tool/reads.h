#pragma once
// zlib's file interface works on plain and compressed input. The runtime
// library in the build environment is packaged without the C headers.
extern "C" {
struct gzFile_s;
gzFile_s* gzopen(const char*, const char*);
int gzbuffer(gzFile_s*, unsigned);
int gzread(gzFile_s*, void*, unsigned);
int gzclose(gzFile_s*);
}

class Fastq {
    gzFile_s* f;
    vector<char> buf;
    int p=0, end=0;
    bool line(string& s) {
        s.clear();
        for (;;) {
            if (p==end) {
                end=gzread(f,buf.data(),buf.size());
                p=0;
                if (end<0) throw runtime_error("FASTQ read failure");
                if (!end) return !s.empty();
            }
            const char *b=buf.data()+p;
            auto nl=(const char*)memchr(b,'\n',end-p);
            if (nl) {
                s.append(b,nl-b);
                p+=int(nl-b)+1;
                if (!s.empty() && s.back()=='\r') s.pop_back();
                return true;
            }
            s.append(b,end-p);
            p=end;
        }
    }
    string tmp,q;
public:
    explicit Fastq(const string& path): f(gzopen(path.c_str(),"rb")),buf(1<<18) {
        if (!f) throw runtime_error("cannot open "+path);
        gzbuffer(f,1<<18);
    }
    ~Fastq(){gzclose(f);}
    bool get(string& s) {
        if (!line(tmp)) return false;
        if (tmp.empty() || tmp[0]!='@' || !line(s))
            throw runtime_error("expected FASTQ record");
        // Also allow wrapped sequence and quality lines.
        while (line(tmp) && (tmp.empty() || tmp[0]!='+')) s+=tmp;
        if (tmp.empty() || tmp[0]!='+' || !line(q)) throw runtime_error("missing qualities");
        while (q.size()<s.size() && line(tmp)) q+=tmp;
        if (s.size()>32767) throw runtime_error("read exceeds 32767 bases");
        if (q.size()!=s.size()) throw runtime_error("quality length differs");
        static constexpr auto code=[] {
            array<unsigned char,256> tab{};
            for(int i=0;i<4;i++) {
                tab["ACGT"[i]]=i+4;
                tab["acgt"[i]]=i+4;
            }
            return tab;
        }();
        for (size_t i=0;i<s.size();++i) {
            int quality=clamp(q[i]-34,0,30);
            unsigned b=code[(unsigned char)s[i]];
            s[i]=b?b+(quality<<2):0;
        }
        return true;
    }
};

inline char comp(char c) { return c^3; }
inline void flip(string& s) {
    reverse(s.begin(),s.end());
    for (char& c:s) c=comp(c);
}
inline string rev(string s) { flip(s); return s; }

// Scan for the first and last seed of a against b. Position is the
// inferred start of b in a's coordinate system.
template<class F> inline void ends(const string& a, const string& b, F hit) {
    constexpr int K=10, mask=(1<<(2*K))-1;
    int l=0,r=0,z=0;
    for (int i=0; i<K; i++) {
        l=l*4+(a[i]&3);
        r=r*4+(a[a.size()-K+i]&3);
    }
    for (int i=0;i<(int)b.size();i++) {
        z=(z*4+(b[i]&3))&mask;
        if (i>=K-1) {
            if (z==l) hit(K-1-i);
            if (z==r) hit((int)a.size()-1-i);
        }
    }
}

inline void trim(string& s) {
    int l=0,r=s.size();
    while (r>l && (s[r-1]>>2)<10) --r;
    while (l<r && (s[l]>>2)<6) ++l;
    if (r<(int)s.size()) s.resize(r);
    if (l) s.erase(0,l);
    int changes=0, invalid=0;
    for (int i=1; i<(int)s.size(); ++i) {
        changes+=((s[i]^s[i-1])&3)!=0;
        invalid+=s[i]<4;
    }
    if (s.size()<32 || changes<12 || invalid*8>(int)s.size()) s.clear();
}

void combine(string& a, string& b) {
    int m=a.size(),n=b.size();
    if (min(m,n)<20) {trim(a);trim(b);return;}
    flip(b);
    int best=-100, alt=-100, at=-1000000;
    auto consider=[&](int d){
        if (d==at) return;
        int beg=max(0,d), lim=min(m,d+n), ov=lim-beg;
        if (ov<12 || ov<best-8) return;
        int score=ov, bad=0;
        for(int i=beg; i<lim; i++) {
            int x=a[i],y=b[i-d];
            if ((x^y)&3) {
                score-=min(x,y)>=80?7:4;
                if (++bad>ov/10 || score<best-8) return;
            }
        }
        if(score>best) {alt=best; best=score;at=d;}
        else alt=max(alt,score);
    };
    ends(a,b,consider);
    ends(b,a,[&](int d){consider(-d);});
    if (best>=12 && best-alt>=7) {
        int len=at+n;
        a.resize(len);
        for(int i=max(at,0);i<len;++i) {
            int y=b[i-at];
            if (i>=m) {a[i]=y; continue;}
            int x=a[i];
            if ((x^y)&3) a[i]=(max(x,y)&3)|(max(1,abs((x>>2)-(y>>2)))<<2);
            else a[i]=min(31,(x>>2)+(y>>2))*4+(x&3);
        }
        b.clear();
    } else flip(b);
    trim(a); trim(b);
}

struct Library {
    vector<string> reads;
    // Adjacent pairs of indices in this vector are unmerged mates.
    vector<uint32_t> mates;
};

vector<string> split(const string& s,char sep) {
    stringstream in(s);
    string item;
    vector<string> result;
    while (getline(in,item,sep)) result.push_back(item);
    return result;
}

Library load(const filesystem::path& manifest) {
    ifstream tab(manifest);
    string row;
    if (!getline(tab,row)) throw runtime_error("cannot read manifest");
    Library lib;
    const int batch=16384;
    struct Batch {
        vector<string> side[2];
        Batch(int size) {for(auto& v:side)v.resize(size);}
    };
    Batch buf[2]={Batch(batch),Batch(batch)};
    vector<array<Sketch,2>> keys(batch);
    DepthTable freq;
    size_t pairs=0,skipped=0;
    while (getline(tab,row)) {
        if (!row.empty() && row.back()=='\r') row.pop_back();
        if (row.empty()) continue;
        auto col=split(row,'\t');
        if (col.size()!=3 || col[1]!="illumina") throw runtime_error("expected illumina manifest");
        auto files=split(col[2],',');
        if (files.size()!=2) throw runtime_error("expected two paths per sample");
        Fastq a(manifest.parent_path()/files[0]), b(manifest.parent_path()/files[1]);
        int old=0;
        for (int round=0;;round^=1) {
            int count[2]={};
            exception_ptr errors[2];
            auto& prev=buf[1-round].side;
            auto fill=[&](int t) {
                try {
                    auto& input=buf[round].side[t];
                    Fastq& f=t?b:a;
                    while (count[t]<batch && f.get(input[count[t]])) count[t]++;
                } catch (...) {errors[t]=current_exception();}
            };
            // While two workers decompress this batch, the others combine
            // the previous batch. Commit in manifest order after the barrier.
            #pragma omp parallel
            {
                int id=omp_get_thread_num(),nt=omp_get_num_threads();
                for(int t=id;t<2;t+=nt) fill(t);
                int helpers=nt>2?nt-2:nt;
                int ix=nt>2?id-2:id;
                if(ix>=0) for(int j=old*ix/helpers;j<old*(ix+1)/helpers;j++){
                    combine(prev[0][j],prev[1][j]);
                    keys[j][0].make(prev[0][j]);
                    keys[j][1].make(prev[1][j]);
                }
            }
            for(auto& err:errors) if(err) rethrow_exception(err);
            if (count[0]!=count[1]) throw runtime_error("different number of mates");
            pairs+=old;
            for (int j=0;j<old;j++) {
                if (!freq.retain(keys[j][0],keys[j][1])) {skipped++; continue;}
                if (!prev[0][j].empty() && !prev[1][j].empty()) {
                    lib.mates.push_back(lib.reads.size());
                    lib.mates.push_back(lib.reads.size()+1);
                }
                for (auto &side:prev) if (!side[j].empty()) lib.reads.push_back(side[j]);
            }
            old=count[0];
            if(!old) break;
        }
    }
    cerr<<pairs<<" pairs, "<<lib.reads.size()<<" fragments, "<<lib.mates.size()/2<<" intact pairs, "<<skipped<<" high depth pairs skipped\n";
    return lib;
}
