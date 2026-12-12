#pragma once
#include "align.h"
#include <bit>

// A spaced word is packed as four-bit reduced letters. Keep the bits
// of the selected positions and mix them before addressing the index.
struct Pattern {
    uint64_t mask=0;
    int k=0,width=0;
    Pattern(int weight,bool alternate=false){
        const char* s[]={"","","","1011","11011","1101011","11101011","1101101011","11101011011","111011010111"};
        const char* other[]={"","","","111","11011","111011","11011011","1110011011","11011011011","110111010111"};
        for(auto c=alternate?other[weight]:s[weight];*c;c++){
            width++; k+=*c=='1'; mask=(mask<<4)|(*c=='1'?15:0);
        }
    }
    template<typename F> void scan(const Protein& p,F emit)const{
        // A RK N DE C Q G H IV LM FY P ST W
        constexpr uint8_t letters[]={0,1,2,3,4,5,3,6,7,8,9,1,9,10,11,12,12,13,10,8,14};
        uint64_t window=0; int run=0;
        auto seq=p.data();
        for(int i=0;i<p.len();i++){
            unsigned a=seq[i];
            window=window*16+letters[a&31];
            run=(a>=64 || (a&31)==20)?0:run+1;
            if(run>=width) {
                uint64_t key=(window&mask)*0x9e3779b97f4a7c15ULL;
                emit(uint32_t(key>>32),i+1-width);
            }
        }
    }
};
struct WordHit{uint32_t tagId,pos;};
struct SeedIndex{
    int shift=0;
    vector<uint32_t> offsets;
    vector<WordHit> table;
    vector<uint32_t> base;
    int lo,hi;
    SeedIndex(const vector<int>& order,int begin,int end,const Pattern& pattern):lo(begin),hi(end){
        int n=end-begin,threads=omp_get_max_threads();
        base.resize(n+1);
        for(int u=0;u<n;u++) base[u+1]=base[u]+db[order[lo+u]].len();
        int bits=clamp<int>(bit_width(base[n]),12,26)-1;
        shift=32-bits;
        const int top=clamp(bits-13,6,10);
        int buckets=1<<top;
        struct Record{uint32_t key,id,pos;};
        // First split by high bits so each worker builds small disjoint
        // portions of the full table with local random writes.
        vector<vector<vector<Record>>> lists(threads,vector<vector<Record>>(buckets));
        for(auto &v:lists) for(auto& bucket:v)
            bucket.reserve(8+size_t(base[n]*1.10/threads/buckets));
        #pragma omp parallel for schedule(static)
        for(int u=0;u<n;u++){
            auto &v=lists[omp_get_thread_num()];
            pattern.scan(db[order[lo+u]],[&](uint32_t key,int pos){
                v[key>>(32-top)].push_back({key,uint32_t(u),uint32_t(pos)+base[u]});
            });
        }
        vector<uint32_t> start(buckets+1);
        for(int b=0;b<buckets;b++){
            start[b+1]=start[b]; for(auto &v:lists) start[b+1]+=v[b].size();
        }
        offsets.resize((1<<bits)+1);
        offsets.back()=start.back();
        table.resize(start.back());
        #pragma omp parallel for schedule(dynamic)
        for(int b=0;b<buckets;b++){
            for(auto &v:lists) for(auto r:v[b]) ++offsets[r.key>>shift];
            uint32_t s=start[b];
            for(int j=b<<(bits-top);j<((b+1)<<(bits-top));j++) offsets[j]=s+=offsets[j];
            for(int l=threads-1;l>=0;--l) for(auto it=lists[l][b].rbegin();it!=lists[l][b].rend();++it){
                auto [key,id,pos]=*it;
                table[--offsets[key>>shift]]={(key<<24)|id,pos};
            }
        }
    }
};
struct Anchor{
    int score=0;
    int x,y,left,right;
};
inline void screen(const uint8_t* x,const uint8_t* y,int a,int b,int width,int threshold,Anchor& hit){
    if(hit.score && hit.y-hit.x==b-a && a>=hit.left && a+width<=hit.right) return;
    auto q=x+a,t=y+b;
    int s=0,mx=0,from=0,to=width;
    for(int k=0;k<width;k++) s+=adjusted[q[k]][t[k]];
    if(s<5) return;
    int v=0;
    for(int z=-1;;--z){
        v+=adjusted[q[z]][t[z]];
        if(v>mx) {mx=v;from=z;}
        if(mx-v>14) break;
    }
    s+=mx; mx=v=0;
    for(int z=width;;++z){
        v+=adjusted[q[z]][t[z]];
        if(v>mx) {mx=v;to=z+1;}
        if(mx-v>14) break;
    }
    s+=mx;
    if(s>=threshold && s>hit.score){
        int mid=(to+from)/2;
        hit={s,a+mid,b+mid,a+from,a+to};
    }
}

#include "represent.h"

struct Candidate{
    int j;
    float rank;
};
inline bool betterHit(const Edge& a,const Edge& b){
    float x=a.s*(.8f+.2f*a.coverage),y=b.s*(.8f+.2f*b.coverage);
    return x!=y?x>y:a.b<b.b;
}
void findBlock(const vector<int>& order,const SeedIndex& index,const Pattern& pattern,vector<vector<Edge>>& found,const vector<vector<int>>& exclude,bool rescue){
    const int n=order.size(),w=pattern.width,k=pattern.k;
    const int lo=index.lo,hi=index.hi;
    int allowed=max(60,min(300,genomes*2+24));
    int threshold=min(58,41+(k-4)*4)-(rescue?2:0);
    int keep=rescue?40:min(112,64+genomes);
    int cap=rescue?24:min(64,32+genomes);
    #pragma omp parallel
    {
        vector<Anchor> hits(hi-lo);
        vector<int> seen;
        vector<int> voted(genomes,-1);
        vector<Candidate> cand;
        #pragma omp for schedule(dynamic,8)
        for(int ii=lo+1;ii<n;ii++){
            int i=order[ii];
            auto& q=db[i]; auto x=q.data();
            seen.clear();
            if(!exclude.empty()) for(int jj:exclude[ii])
                if(jj>=lo && jj<hi) hits[jj-lo].score=-1;
            pattern.scan(q,[&](uint32_t key,int a) {
                uint32_t bucket=key>>index.shift;
                int l=index.offsets[bucket],r=index.offsets[bucket+1];
                if(r-l>allowed) return;
#ifdef __AVX2__
                auto qv=_mm256_loadu_si256((const __m256i*)(x+a+w/2-16));
                auto valid=_mm256_cmpgt_epi8(_mm256_set1_epi8(31),qv);
#endif
                for(int p=l;p<r;p++){
                    auto [tag,pos]=index.table[p];
                    int u=tag&0xffffff;
                    if(u+lo>=ii) break;
                    if((tag>>24)!=(key&255)) continue;
                    int j=order[lo+u];
                    auto& t=db[j];
                    int b=pos-index.base[u];
                    auto y=t.data();
#ifdef __AVX2__
                    auto tv=_mm256_loadu_si256((const __m256i*)(y+b+w/2-16));
                    int mask=_mm256_movemask_epi8(_mm256_and_si256(valid,_mm256_cmpeq_epi8(qv,tv)));
                    int exact=__builtin_popcount(mask);
#else
                    int exact=0;
                    for(int l=w/2-16;l<w/2+16;l++)
                        exact+=(x[a+l]<31 && x[a+l]==y[b+l]);
#endif
                    if(exact<k+2 && min(q.len(),t.len())>=35) continue;
                    auto& hit=hits[u];
                    int old=hit.score;
                    if(old<0) continue;
                    screen(x,y,a,b,w,threshold,hit);
                    if(!old && hit.score) seen.push_back(u);
                }
            });
            cand.clear();
            for(int u:seen){
                auto& t=db[order[lo+u]];
                const auto& h=hits[u];
                float r=h.score/sqrtf(t.len()+100.f);
                cand.push_back({u,r});
            }
            if((int)cand.size()>keep){
                // Reserve some alignment slots for different proteomes.
                // Otherwise one large expansion can crowd out all outgroups.
                auto higher=[](auto a,auto b){
                    return a.rank!=b.rank?a.rank>b.rank:a.j<b.j;
                };
                int prefix=min<int>(cand.size(),keep*4);
                partial_sort(cand.begin(),cand.begin()+prefix,cand.end(),higher);
                int count=0;
                for(int r=0;r<prefix && count<keep;r++){
                    int g=db[order[lo+cand[r].j]].genome;
                    if(count<keep*2/3 || voted[g]!=ii){
                        voted[g]=ii;
                        swap(cand[count++],cand[r]);
                    }
                }
                if(count<keep) partial_sort(cand.begin()+count,cand.begin()+keep,cand.begin()+prefix,higher);
                cand.resize(keep);
            }
            for(auto candidate:cand){
                int u=candidate.j;
                int j=order[lo+u];
                auto& t=db[j];
                const auto& h=hits[u];
                int overlap=h.right-h.left;
                Stretch v{h.score,overlap,overlap};
                if(overlap<min(q.len(),t.len())*.94 || h.score<min(q.self,t.self)*.58){
                    if(h.score>.42f*min(q.self,t.self)) v=anchored<32>(q,t,h.x,h.y);
                    else v=anchored<64>(q,t,h.x,h.y);
                }
                float sim=v.score/sqrtf(float(q.self)*t.self);
                float coverage=sqrtf(float(v.q)*v.t/(float(q.len())*t.len()));
                // Approximate the increasing background maxima for longer
                // proteins and larger searches. This is a filter, not an E-value.
                float cutoff=max(49.f,3.85f*(logf(float(q.len())*t.len()*(n+100.f))-2.7f));
                if(v.score>=cutoff && (sim>=.085f || (sim>=.034f && coverage>.14f)))
                    found[ii].push_back({i,j,sim,coverage});
            }
            auto& keepers=found[ii];
            if((int)keepers.size()>cap){
                nth_element(keepers.begin(),keepers.begin()+cap,keepers.end(),betterHit);
                keepers.resize(cap);
            }
            for(int u:seen) hits[u].score=0;
            if(!exclude.empty()) for(int jj:exclude[ii])
                if(jj>=lo && jj<hi) hits[jj-lo].score=0;
        }
    }
}
// Search indexed proteins against all later ones. In the second pass
// only the prefix of poorly connected proteins is indexed.
void searchPass(const vector<int>& order,int targets,const Pattern& pattern,
                vector<Edge>& edges,size_t first,bool rescue){
    int n=order.size();
    note(rescue?"second word weight":"word weight",pattern.k);
    vector<vector<int>> exclude;
    if(rescue){
        exclude.resize(n);
        vector<int> rank(db.size());
        for(int i=0;i<n;i++) rank[order[i]]=i;
        for(size_t i=first;i<edges.size();i++){
            auto& e=edges[i];
            int a=rank[e.a],b=rank[e.b];
            if(a<b) swap(a,b);
            if(b<targets) exclude[a].push_back(b);
        }
    }
    vector<vector<Edge>> found(n);
    for(int lo=0;lo<targets;){
        int hi=lo; size_t total=0;
        while(hi<targets && total<48000000 && hi-lo<1000000) total+=db[order[hi++]].len();
        SeedIndex index(order,lo,hi,pattern);
        findBlock(order,index,pattern,found,exclude,rescue);
        lo=hi;
    }
    size_t count=edges.size(); for(auto& v:found) count+=v.size();
    edges.reserve(count);
    for(auto& v:found) {
        edges.insert(edges.end(),v.begin(),v.end());
        vector<Edge>().swap(v);
    }
}
int weight(size_t letters,size_t limit){
    int k=4;
    while(letters>limit && k<9){limit*=10; ++k;}
    return k;
}
vector<Edge> search(){
    vector<Edge> edges;
    vector<int> order=representatives(edges);
    size_t letters=0;
    for(int i:order) letters+=db[i].len();
    int k=weight(letters,205000);
    size_t first=edges.size();
    searchPass(order,order.size(),Pattern(k),edges,first,false);
    if(k>=5){
        // Revisit proteins with sparse neighborhoods. Keep linked proteins
        // as possible matches, but do not align the same pair again.
        vector<int> connections(db.size());
        for(size_t i=first;i<edges.size();i++){
            auto& e=edges[i];
            if(e.s>.105f && e.coverage>.25f && db[e.a].genome!=db[e.b].genome){
                connections[e.a]++;connections[e.b]++;
            }
        }
        int need=min(4,max(2,genomes/2));
        int targets=stable_partition(order.begin(),order.end(),[&](int i){
            return connections[i]<need;
        })-order.begin();
        if(targets>0) {
            size_t work=0;
            for(int j=0;j<targets;j++) work+=db[order[j]].len();
            int k2=min(k,weight(work,670000));
            note("sparse queries",targets);
            searchPass(order,targets,Pattern(k2,true),edges,first,true);
        }
    }
    return edges;
}
