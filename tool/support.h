#pragma once
// Recover missing edges in sparse neighborhoods. For example, a protein
// that was represented by a close relative in the index can gain direct
// evidence of a second copy in its own genome.
struct Adjacency {
    vector<size_t> off;
    vector<int> idx;
    Adjacency(const vector<Edge>& edges):off(db.size()+1) {
        for(auto& e:edges){++off[e.a];++off[e.b];}
        partial_sum(off.begin(),off.end(),off.begin());
        idx.resize(off.back());
        for(int i=0;i<(int)edges.size();i++){
            auto& e=edges[i];idx[--off[e.a]]=idx[--off[e.b]]=i;
        }
    }
    size_t degree(int i)const {return off[i+1]-off[i];}
};

struct PairIndex {
    array<int,4096> pos;
    vector<int> used;
    Pattern triplet{3};
    PairIndex(){pos.fill(-1);}
    void set(const Protein& q){
        for(int k:used) pos[k]=-1;
        used.clear();
        triplet.scan(q,[&](uint32_t key,int z){
            int k=key>>20;
            if(pos[k]<0) used.push_back(k);
            pos[k]=z;
        });
    }
    Edge compare(int a,int b){
        auto& q=db[a];auto& t=db[b];
        Anchor h;
        triplet.scan(t,[&](uint32_t key,int z){
            int k=pos[key>>20]; if(k<0) return;
            screen(q.data(),t.data(),k,z,triplet.width,30,h);
        });
        if(!h.score) return {};
        auto v=anchored<64>(q,t,h.x,h.y);
        float s=v.score/sqrtf(float(q.self)*t.self);
        float c=sqrtf(float(v.q)*v.t/(float(q.len())*t.len()));
        if(v.score<54 || s<.04f || (s<.11f && c<.25f)) return {};
        return {a,b,s,c};
    }
};
void complete(vector<Edge>& edges){
    const int n=db.size();
    Adjacency graph(edges);
    // Limiting both the number of intermediates and fan-out is essential
    // for repeats. Only consider triangles where an arm is substantial.
    constexpr int maxExtra=3;
    vector<array<int,maxExtra>> extra(n);
    #pragma omp parallel for schedule(dynamic,256)
    for(int i=0;i<n;i++){
        auto& targets=extra[i]; targets.fill(-1);
        if(graph.degree(i)>6 || !graph.degree(i)) continue;
        array<float,maxExtra> best={};
        int cap=(genomes>=24 && graph.degree(i)==1)?1:maxExtra;
        for(size_t u=graph.off[i];u<graph.off[i+1];u++){
            auto& x=edges[graph.idx[u]];
            int j=i^x.a^x.b;
            if(x.s<.065f || x.coverage<.20f || graph.degree(j)>64) continue;
            if(graph.degree(i)==1 && x.s>.66f && graph.degree(j)>10) continue;
            for(size_t v=graph.off[j];v<graph.off[j+1];v++){
                auto& y=edges[graph.idx[v]];
                int k=j^y.a^y.b;
                if(i==k || min(x.s,y.s)<.065f || max(x.s,y.s)<.2f || y.coverage<.20f) continue;
                float quality=min(x.s,y.s)*(.5f+.5f*max(x.s,y.s));
                if(db[k].genome==db[i].genome) quality*=1.2f;
                if(quality<=best[cap-1]) continue;
                bool present=false;
                for(size_t w=graph.off[i];w<graph.off[i+1];w++){
                    auto& e=edges[graph.idx[w]];
                    if(e.a==k || e.b==k){present=true;break;}
                }
                if(present) continue;
                int a=0;
                while(a<cap-1 && targets[a]!=k) ++a;
                if(quality<=best[a]) continue;
                while(a>0 && quality>best[a-1]){
                    targets[a]=targets[a-1];best[a]=best[a-1];--a;
                }
                targets[a]=k;best[a]=quality;
            }
        }
    }
    vector<vector<Edge>> add(n);
    #pragma omp parallel
    {
        PairIndex index;
        #pragma omp for schedule(dynamic,64)
        for(int i=0;i<n;i++){
            if(extra[i][0]<0) continue;
            bool set=false;
            for(int k:extra[i]){
                if(k<0) break;
                if(k<i && find(extra[k].begin(),extra[k].end(),i)!=extra[k].end()) continue;
                if(!set){index.set(db[i]);set=true;}
                Edge e=index.compare(i,k);
                if(e.s) add[i].push_back(e);
            }
        }
    }
    size_t count=0;for(auto& v:add) count+=v.size();
    if(count){
        note("additional matches",count);
        edges.reserve(edges.size()+count);
        for(auto& v:add) edges.insert(edges.end(),v.begin(),v.end());
    }
}
