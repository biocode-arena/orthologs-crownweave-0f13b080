#include "search.h"
#include "support.h"
#include "group.h"
int main(int argc,char** argv) try {
    if(argc!=4) return 1;
    omp_set_num_threads(max(1,atoi(argv[3])));
    start=omp_get_wtime();
    readTar(argv[1]);
    note("proteins",db.size());
    prepare();
    auto e=search();
    complete(e);
    note("matches",e.size());
    for(auto &p:db) vector<uint8_t>().swap(p.seq);
    auto groups=partition(e);
    ofstream out(argv[2]);
    for(int i=0;i<(int)db.size();++i) out<<"CW"<<groups[i]<<'\t'<<db[i].id<<'\n';
    out.close();
    if(!out) throw runtime_error("Cannot write partition");
    note("wrote",db.size());
    return 0;
} catch(const exception& ex) { fprintf(stderr,"%s\n",ex.what());return 1; }
