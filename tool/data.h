#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
using namespace std;

// Integer half-bit BLOSUM62 scores in ARNDCQEGHILKMFPSTWYV order.
alignas(64) constexpr int8_t sub[21][32] = {
{4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0,-2},
{-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3,-2},
{-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3,-2},
{-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3,-2},
{0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-2},
{-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2,-2},
{-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2,-2},
{0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3,-2},
{-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3,-2},
{-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3,-2},
{-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1,-2},
{-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2,-2},
{-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1,-2},
{-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1,-2},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2,-2},
{1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2,-2},
{0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0,-2},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3,-2},
{-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1,-2},
{0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4,-2},
{-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2,-2}
};
struct Protein {
    string id;
    vector<uint8_t> seq;
    int genome;
    int self=0;
    int length=0;
    int len() const { return length; }
    const uint8_t* data() const { return seq.data()+64; }
};
vector<Protein> db;
int genomes=0;
double start;
void note(const char* msg,size_t count) {
    fprintf(stderr,"[%.3fs] %s %zu\n",omp_get_wtime()-start,msg,count);
}

// FASTA identifiers are the first tokens, and may contain UTF-8.
int whiteSpace(const string& s,size_t i,size_t end){
    unsigned char c=s[i];
    if(c<128) return c<=32;
    if(i+1>=end) return 0;
    unsigned char b=s[i+1];
    if(c==0xc2 && (b==0xa0 || b==0x85)) return 2;
    if(i+2>=end) return 0;
    unsigned char d=s[i+2];
    if(c==0xe2 && b==0x80 && ((d>=0x80 && d<=0x8a) || d==0xa8 || d==0xa9 || d==0xaf)) return 3;
    if((c==0xe3 && b==0x80 && d==0x80) || (c==0xe1 && b==0x9a && d==0x80)
            || (c==0xe2 && b==0x81 && d==0x9f)) return 3;
    return 0;
}

// Read one regular member at a time, never creating files with archive names.
void readTar(const string& path) {
    uint8_t alphabet[256];
    fill_n(alphabet,256,20);
    const char* names="ARNDCQEGHILKMFPSTWYV";
    for(int i=0;i<20;i++) alphabet[(int)names[i]]=alphabet[names[i]+32]=i;
    alphabet['U']=alphabet['u']=4;
    ifstream in(path,ios::binary);
    if(!in) throw runtime_error("Cannot open protein archive");
    char header[512];
    string data;
    while(in.read(header,512) && header[0]){
        size_t size=0;
        for(int j=124;j<136;j++) if(header[j]>='0' && header[j]<='7') size=size*8+header[j]-'0';
        size_t padded=(size+511)/512*512;
        if(header[156]!='0' && header[156]!=0){
            in.seekg(padded,ios::cur);
            continue;
        }
        data.resize(padded);
        if(!in.read(data.data(),padded)) throw runtime_error("Short archive member");
        size_t i=0;
        while(i<size){
            size_t end=min(size,data.find('\n',i));
            if(data[i]!='>'){i=end+1;continue;}
            size_t a=i+1;
            while(a<end){
                int len=whiteSpace(data,a,end);
                if(!len) break;
                a+=len;
            }
            size_t b=a;
            while(b<end && !whiteSpace(data,b,end)) ++b;
            if(b==a) throw runtime_error("Empty FASTA identifier");
            size_t begin=min(size,end+1);
            i=begin;
            while(i<size && data[i]!='>') i=min(size,data.find('\n',i))+1;
            size_t stop=min(size,i);
            db.push_back({data.substr(a,b-a),{},genomes});
            auto &p=db.back();
            p.seq.resize(stop-begin+128,31);
            for(size_t j=begin;j<stop;j++){
                unsigned char c=data[j];
                if(c<=32 || c=='*' || c=='-' || c=='.') continue;
                uint8_t v=alphabet[c];
                p.seq[64+p.length++]=v;
                p.self+= v==20?5:sub[v][v];
            }
        }
        ++genomes;
    }
    if(db.empty()) throw runtime_error("No FASTA records");
}
struct Edge {
    int a,b;
    float s,coverage;
    float left=0,right=0;
};
