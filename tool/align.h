#pragma once
#include "data.h"
#ifdef __AVX2__
#include <immintrin.h>
#endif

// Low 5 bits are the residue. Penalize unusually self-similar neighborhoods
// on both sides of an alignment. Padding is charged as a hard mismatch.
alignas(64) int8_t adjusted[128][128];
alignas(32) int8_t rows[128][32];
void prepare() {
    for(int x=0;x<128;x++) for(int y=0;y<128;y++) {
        int s=((x&31)>20 || (y&31)>20)?-64:sub[x&31][y&31]-(x>>5);
        if(y<32) rows[x][y]=s;
        adjusted[x][y]=s-(y>>5);
    }
    #pragma omp parallel for schedule(dynamic,128)
    for(int k=0;k<(int)db.size();k++) {
        auto& p=db[k];
        int n=p.len();
        auto v=p.seq.data()+64;
        for(int i=0;i<n;i++){
            int l=max(0,i-12),r=min(n,i+13);
            auto a=v[i];
            int sum=-sub[a][a],same=-1;
            for(int j=l;j<r;j++){
                int b=v[j]&31;
                sum+=sub[a][b]; same+=(a==b);
            }
            int size=max(12,r-l-1);
            int bias=(sum*3>=size || same*4>=size) + (sum*5>=size*6 || same*5>=2*size)
                    +(same*5>=3*size);
            v[i]=a+32*bias;
        }
    }
}
struct Stretch{
    int score,q,t;
};
// Extend from a seed along a band with affine gap penalties. The center
// of row i is the alignment of the first i residues of each suffix.
template<int step,int band>
Stretch linear(const uint8_t *a,int n,const uint8_t *b,int m) {
    int h[band+1],v[band+1];
    fill_n(v,band+1,-10000);
    for(int k=0;k<=band;k++) h[k]= k<band/2?-10000:(k==band/2?0:-10-(k-band/2));
    h[band]=-10000;
    Stretch best={};
    for(int i=1;i<=min(n,m+band/2);i++){
        int left=-10000,f=-10000,top=-10000;
        for(int k=0;k<band;k++){
            int j=i-band/2+k;
            v[k]=max(v[k+1]-1,h[k+1]-11);
            f=max(f-1,left-11);
            int d=(j<=0 || j>m)?-10000:h[k]+adjusted[a[step*(i-1)]][b[step*(j-1)]];
            left=h[k]=max({d,v[k],f});
            top=max(top,left);
            if(left>best.score) best={left,i,j};
        }
        if((i&15)==0 && top<best.score-83) break;
    }
    return best;
}

#ifdef __AVX2__
inline __m128i across16(__m128i v){
    v=_mm_max_epi16(v,_mm_srli_si128(v,8));
    v=_mm_max_epi16(v,_mm_srli_si128(v,4));
    return _mm_max_epi16(v,_mm_srli_si128(v,2));
}
inline __m128i low8(__m256i v){return _mm256_castsi256_si128(v);}
inline __m128i high8(__m256i v){return _mm256_extracti128_si256(v,1);}

template<int step,int band>
inline Stretch stripedBand(const uint8_t *a,int n,const uint8_t *b,int m) {
    // Positive bias leaves room for negative scores. Each set of 8
    // lanes computes a prefix max of score + column, so a horizontal
    // gap can propagate any distance for one open and unit extensions.
    if(min(n,m)>2400) return linear<step,band>(a,n,b,m);
    constexpr int count=band/16, origin=4096;
    const __m256i one=_mm256_set1_epi16(1),open=_mm256_set1_epi16(10);
    const __m256i zero=_mm256_setzero_si256();
    const __m256i pos=_mm256_setr_epi16(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15);
    alignas(32) int16_t init[band+16]={};
    init[band/2]=origin;
    for(int j=band/2+1;j<band;j++) init[j]=origin-10-(j-band/2);
    __m256i h[count+1],gap[count+1],best[count],when[count];
    for(int z=0;z<=count;z++){
        h[z]=_mm256_load_si256((const __m256i*)(init+16*z));
        gap[z]=zero;
        if(z<count){ best[z]=_mm256_set1_epi16(origin); when[z]=zero; }
    }
    int limit=min(n,m+band/2);
    for(int i=1;i<=limit;i++){
        __m128i carry=_mm_setzero_si128();
        __m256i rowMax=zero;
        auto r=rows[a[step*(i-1)]];
        __m128i tab0=_mm_load_si128((const __m128i*)r),tab1=_mm_load_si128((const __m128i*)(r+16));
        #pragma GCC unroll 8
        for(int z=0;z<count;z++) {
            const uint8_t *bp=b+step*(i-1-band/2+16*z);
            __m128i t=_mm_loadu_si128((const __m128i*)(step==1?bp:bp-15));
            if(step==-1) t=_mm_shuffle_epi8(t,_mm_setr_epi8(15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,0));
            __m128i sc=_mm_blendv_epi8(_mm_shuffle_epi8(tab0,t),_mm_shuffle_epi8(tab1,t),_mm_slli_epi16(t,3));
            sc=_mm_sub_epi8(sc,_mm_and_si128(_mm_srli_epi16(t,5),_mm_set1_epi8(3)));
            __m256i d=_mm256_add_epi16(h[z],_mm256_cvtepi8_epi16(sc));
            __m256i ng=_mm256_max_epi16(gap[z],_mm256_sub_epi16(h[z],open));
            __m256i nv=_mm256_max_epi16(gap[z+1],_mm256_sub_epi16(h[z+1],open));
            nv=_mm256_permute2x128_si256(ng,nv,0x21);
            gap[z]=_mm256_sub_epi16(_mm256_alignr_epi8(nv,ng,2),one);
            __m256i x=_mm256_max_epi16(d,gap[z]);
            __m256i offset=_mm256_add_epi16(pos,_mm256_set1_epi16(16*z));
            __m256i y=_mm256_add_epi16(x,offset);
            y=_mm256_max_epi16(y,_mm256_slli_si256(y,2));
            y=_mm256_max_epi16(y,_mm256_slli_si256(y,4));
            y=_mm256_max_epi16(y,_mm256_slli_si256(y,8));
            __m128i l=_mm_max_epi16(low8(y),carry);
            __m128i u=_mm_max_epi16(high8(y),_mm_shuffle_epi8(l,_mm_set1_epi16(0x0f0e)));
            carry=_mm_shuffle_epi8(u,_mm_set1_epi16(0x0f0e));
            y=_mm256_inserti128_si256(_mm256_castsi128_si256(l),u,1);
            h[z]=_mm256_max_epi16(x,_mm256_sub_epi16(y,_mm256_add_epi16(offset,open)));
            rowMax=_mm256_max_epi16(rowMax,h[z]);
            when[z]=_mm256_blendv_epi8(when[z],_mm256_set1_epi16(i),_mm256_cmpgt_epi16(h[z],best[z]));
            best[z]=_mm256_max_epi16(best[z],h[z]);
        }
        if((i&15)==0){
            __m256i mx=best[0];
            for(int z=1;z<count;z++) mx=_mm256_max_epi16(mx,best[z]);
            int all=_mm_extract_epi16(across16(_mm_max_epi16(low8(mx),high8(mx))),0);
            if(!_mm256_movemask_epi8(_mm256_cmpgt_epi16(rowMax,_mm256_set1_epi16(all-84)))) break;
        }
    }
    Stretch out={};
    for(int z=0;z<count;z++){
        alignas(32) int16_t s[16],w[16];
        _mm256_store_si256((__m256i*)s,best[z]);
        _mm256_store_si256((__m256i*)w,when[z]);
        for(int k=0;k<16;k++){
            int v=s[k]-origin;
            if(v>out.score || (v==out.score && w[k]<out.q))
                out={v,w[k],w[k]+16*z+k-band/2};
        }
    }
    return out;
}
#endif
template<int step,int band>
Stretch extend(const uint8_t *a,int n,const uint8_t *b,int m) {
    if(!n || !m) return {};
#ifdef __AVX2__
    return stripedBand<step,band>(a,n,b,m);
#else
    return linear<step,band>(a,n,b,m);
#endif
}

template<int band>
Stretch anchored(const Protein& q,const Protein& t,int a,int b) {
    auto x=q.data()+a, y=t.data()+b;
    auto l=extend<-1,band>(x-1,a,y-1,b);
    auto r=extend<1,band>(x+1,q.len()-a-1,y+1,t.len()-b-1);
    return {l.score+r.score+adjusted[*x][*y],1+l.q+r.q,1+l.t+r.t};
}
