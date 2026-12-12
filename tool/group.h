#pragma once
#include "data.h"

inline int tax(int x) {return db[x].genome;}
inline float balance(int a,int b){
    return sqrtf(float(min(db[a].len(),db[b].len()))/max(db[a].len(),db[b].len()));
}
inline float ranking(const Edge& e) {
    return e.s*(.82f+.18f*e.coverage);
}

struct Partition {
    vector<int> par;
    vector<vector<int>> members;
    Partition(int n):par(n),members(n) {
        iota(par.begin(),par.end(),0);
        for(int i=0;i<n;i++) members[i].push_back(i);
    }
    int find(int a){while(par[a]!=a) a=par[a]=par[par[a]]; return a;}
    void join(int a,int b){
        if(members[a].size()<members[b].size()) swap(a,b);
        par[b]=a;
        members[a].insert(members[a].end(),members[b].begin(),members[b].end());
        vector<int>().swap(members[b]);
    }
    void compress(){for(int i=0;i<(int)par.size();i++) find(i);}
};
struct Scale {
    // Sparse, empirical genome distances estimated from reciprocal hits.
    vector<vector<pair<int,float>>> dist;
    float root=.5f;
    // In a panel of close relatives even an isolated reciprocal match
    // is suspect if much weaker than the typical between-genome scores.
    float floorScore() const {return max(0.f,.49f-1.18f*root);}
    float get(int a,int b) const {
        if(a==b) return 0;
        if(a>b) swap(a,b);
        auto& v=dist[a];
        auto it=lower_bound(v.begin(),v.end(),pair<int,float>(b,-1));
        return it==v.end() || it->first!=b?root:it->second;
    }
    void estimate(const vector<Edge>& edges){
        dist.resize(genomes);
        vector<vector<int>> byTax(genomes);
        for(int i=0;i<(int)edges.size();++i){
            auto &e=edges[i];
            int a=tax(e.a),b=tax(e.b);
            if(a!=b && min(e.left,e.right)>.99f && e.s>.085f && e.coverage>.25f)
                byTax[min(a,b)].push_back(i);
        }
        vector<int> count(genomes);
        vector<double> total(genomes);
        vector<float> values;
        for(int i=0;i<genomes;i++){
            vector<int> seen;
            for(int j:byTax[i]){
                auto& e=edges[j];
                int b=max(tax(e.a),tax(e.b));
                if(!count[b]++) seen.push_back(b);
                total[b]+=1-min(.999f,e.s);
            }
            sort(seen.begin(),seen.end());
            for(int b:seen){
                float d=total[b]/count[b];
                if(count[b]>=5) {
                    dist[i].emplace_back(b,d);
                    values.push_back(d);
                }
                count[b]=0; total[b]=0;
            }
        }
        if(!values.empty()) {
            int j=int(.78f*(values.size()-1));
            nth_element(values.begin(),values.begin()+j,values.end());
            root=clamp(values[j],.035f,.8f);
        }
    }
};
// For each end of each edge, compare to the best hit in the opposite
// proteome. The lower quartile of the best hits estimates a gene's scale.
vector<float> compareHits(vector<Edge>& edges,const Adjacency& graph){
    int n=db.size();
    auto& off=graph.off;
    auto& adj=graph.idx;
    vector<float> scale(n);
    #pragma omp parallel if(n>2000)
    {
        vector<float> peak(genomes);
        vector<int> seen;
        vector<float> level;
        #pragma omp for schedule(dynamic,512)
        for(int i=0;i<n;i++){
            seen.clear();level.clear();
            for(size_t j=off[i];j<off[i+1];j++){
                auto& e=edges[adj[j]];
                int b=tax(i==e.a?e.b:e.a);
                if(peak[b]==0) seen.push_back(b);
                peak[b]=max(peak[b],ranking(e));
            }
            for(size_t j=off[i];j<off[i+1];j++){
                auto& e=edges[adj[j]];
                int b=tax(i==e.a?e.b:e.a);
                (i==e.a?e.left:e.right)=ranking(e)/peak[b];
            }
            for(int g:seen){
                if(g!=tax(i)) level.push_back(peak[g]);
                peak[g]=0;
            }
            if(!level.empty()){
                int j=(level.size()-1)/4;
                nth_element(level.begin(),level.begin()+j,level.end());
                scale[i]=level[j];
            }
        }
    }
    return scale;
}

// Reciprocal best hits can result from complementary gene losses. When
// both endpoints have reliable matches in third genomes, check whether
// those matches are consistently to different copies.
struct Witnesses {
    const Adjacency& graph;
    const vector<Edge>& edges;
    vector<int> choice,seen,agrees,common;
    int epoch=0;
    Witnesses(const Adjacency& g,const vector<Edge>& e):
        graph(g),edges(e),choice(genomes),seen(genomes),agrees(genomes){}
    bool contradicts(const Edge& link) {
        if(link.s>.87f || graph.degree(link.a)<3 || graph.degree(link.b)<3) return false;
        ++epoch;
        int a=link.a,b=link.b;
        if(graph.degree(a)>graph.degree(b)) swap(a,b);
        int discordant=0,matched=0;
        float cut=max(.14f,.64f*link.s);
        for(size_t u=graph.off[a];u<graph.off[a+1];u++){
            auto& x=edges[graph.idx[u]];
            if(min(x.left,x.right)<.94f || x.s<cut || x.coverage<.28f) continue;
            int j=x.a^x.b^a,g=tax(j);
            if(g==tax(a) || g==tax(b)) continue;
            // A tie is ambiguous and cannot count against a union.
            choice[g]=seen[g]==epoch?-1:j;
            seen[g]=epoch;
        }
        common.clear();
        for(size_t u=graph.off[b];u<graph.off[b+1];u++){
            auto& x=edges[graph.idx[u]];
            if(min(x.left,x.right)<.94f || x.s<cut || x.coverage<.28f) continue;
            int j=x.a^x.b^b,g=tax(j);
            if(seen[g]!=epoch || choice[g]<0) continue;
            if(agrees[g]!=epoch) {
                if(agrees[g]==-epoch || choice[g]==j) agrees[g]=epoch;
                else agrees[g]=-epoch;
                common.push_back(g);
            }
        }
        for(int g:common){
            if(agrees[g]==epoch) matched++;
            else discordant++;
        }
        return discordant>=2 && discordant>3*matched;
    }
};

void cores(Partition& p,vector<Edge>& edges,const vector<float>& scale,const Adjacency& graph,float floorScore){
    Witnesses witnesses(graph,edges);
    struct Link{float priority;int i;};
    vector<Link> order;
    for(int i=0;i<(int)edges.size();i++){
        auto& e=edges[i];
        float mutual=min(e.left,e.right);
        if(tax(e.a)==tax(e.b) || mutual<.965f || e.s<.14f || e.coverage<.30f) continue;
        float r=ranking(e);
        if(r<.61f*min(scale[e.a],scale[e.b]) || e.s<floorScore) continue;
        order.push_back({r*mutual*mutual,i});
    }
    sort(order.begin(),order.end(),[](auto a,auto b){
        return a.priority!=b.priority?a.priority>b.priority:a.i<b.i;
    });
    vector<int> mark(genomes,-1);
    vector<uint64_t> bits(db.size());
    for(int i=0;i<(int)db.size();++i) bits[i]=1ULL<<(tax(i)%64);
    for(auto x:order){
        auto& e=edges[x.i];
        int a=p.find(e.a),b=p.find(e.b);
        if(a==b) continue;
        if(p.members[a].size()+p.members[b].size()>size_t(genomes)) continue;
        if(bits[a]&bits[b]){
            if(genomes<=64) continue;
            bool overlap=false;
            for(int m:p.members[a]) mark[tax(m)]=x.i;
            for(int m:p.members[b]) if(mark[tax(m)]==x.i){overlap=true;break;}
            if(overlap) continue;
        }
        if(witnesses.contradicts(e)){
            e.left*=.75f; e.right*=.75f;
            continue;
        }
        // Defer a tenuous bridge between two established groups until
        // all contacts between the two groups can be counted together.
        if(e.s<.26f && min(p.members[a].size(),p.members[b].size())>=3) continue;
        bits[a]=bits[b]=(bits[a]|bits[b]);
        p.join(a,b);
    }
    p.compress();
}

struct Boundary {int a,b,idx;};
struct Proposal {float weight;int a,b;};
struct MergeEvidence {
    const Partition& p;
    const Scale& scale;
    const vector<float>& typical;
    const vector<Edge>& edges;
    vector<int> color,covered;
    vector<int> common,ga,gb;
    MergeEvidence(const Partition& pp,const Scale& s,const vector<float>& t,const vector<Edge>& e):
        p(pp),scale(s),typical(t),edges(e),color(genomes),covered(genomes){}
    float breadth(const vector<int>& v) const {
        if(v.size()<2) return 0;
        int far=v.front(); float d=0;
        for(int g:v) if(float x=scale.get(v.front(),g);x>d){far=g;d=x;}
        for(int g:v) d=max(d,scale.get(far,g));
        return d;
    }
    float evaluate(int a,int b,const Boundary *lo,const Boundary *hi){
        // Put the smaller set on the left.
        if(p.members[a].size()>p.members[b].size()) swap(a,b);
        ga.clear();gb.clear();common.clear();
        for(int m:p.members[a]){
            int g=tax(m);
            if(!color[g]){color[g]=1;ga.push_back(g);}
        }
        for(int m:p.members[b]){
            int g=tax(m);
            if(color[g]==1) common.push_back(g);
            if(color[g]<2){color[g]+=2;gb.push_back(g);}
        }
        float width=breadth(common);
        float complete=0,strength=0, local=0, quality=0, reciprocal=0, competition=0;
        float outside=0,distant=0,partner=0,inside=0,reverse=0;
        int links=0,na=0,nb=0,rb=0,votes=0;
        for(auto ptr=lo;ptr!=hi;ptr++){
            auto& e=edges[ptr->idx];
            float s=e.s,rel=e.left,back=e.right;
            int x=e.a,y=e.b;
            if(p.par[x]!=a){swap(x,y);swap(rel,back);}
            int gx=tax(x),gy=tax(y);
            float bal=balance(x,y),cv=e.coverage;
            float shortCover=min(1.f,cv/bal);
            float fit=min(1.f,s/bal);
            // Retain support for truncated sequences while discounting a
            // short local alignment in a pair of multi-domain proteins.
            if(s<.098f && (cv<.22f || shortCover<.28f) && fit<.19f) continue;
            if(s<.068f && cv<.28f) continue;
            if(!(covered[gx]&1)){covered[gx]|=1;na++;}
            if(!(covered[gy]&2)){covered[gy]|=2;nb++;}
            ++links;
            float q=ranking(e);
            strength=max(strength,s);
            if(cv>.50f) complete=max(complete,s);
            quality=max(quality,q);
            local=max(local,min(fit,shortCover));
            if(gx==gy || (color[gx]==3 && color[gy]==3)) inside=max(inside,s);
            if(gx!=gy){
                float co=min(rel,back);
                if(co>.95f) ++rb;
                reciprocal=max(reciprocal,co);
                competition=max(competition,min(1.f,q/max(.01f,min(typical[x],typical[y])))*co);
                if(color[gy]==2 && rel>.82f){
                    outside=max(outside,s);
                    partner=max(partner,back);
                    if(scale.get(gx,gy)>width*1.16f){
                        distant=max(distant,s);++votes;
                    }
                }
                if(color[gx]==1 && back>.82f) reverse=max(reverse,s);
            }
        }
        for(int g:ga) color[g]=covered[g]=0;
        for(int g:gb) color[g]=covered[g]=0;
        if(!links || max(strength,.80f*local)<scale.floorScore()) return 0;
        int small=min(ga.size(),gb.size()),large=max(ga.size(),gb.size());
        float core=quality+.035f*min(3,min(na,nb)-1);
        bool substantial=strength>=.13f || local>=.26f;
        if(common.empty()){
            // Complementary sets need a competitive cross-species match.
            if(reciprocal<.81f || competition<.42f) return 0;
            if(!rb && (links<2 || strength<.115f)) return 0;
            if(small>=3 && min(na,nb)<2 && strength<.38f) return 0;
            if(large>=4 && links==1 && strength<.19f && local<.32f) return 0;
            if(!substantial && complete<.105f && (links<2 || !rb || (strength<.082f && links<3))) return 0;
            return core*(.75f+.25f*competition);
        }
        // A duplication retained across deeply separated genomes is
        // evidence of two ancestral copies. Measure breadth using
        // substitutions, rather than the number of genomes alone.
        if(common.size()>=2 && width>.76f*scale.root && common.size()*5>=size_t(small)) return 0;
        if(common.size()>=2 && width>.91f*scale.root) return 0;
        float recent=clamp(1.f-1.25f*scale.root,.32f,.96f);
        if(outside>=max(.72f,recent) && partner>.88f && common.size()==1) return core;
        if(!outside && !reverse){
            if(strength<recent || local<.47f || (!inside && !rb)) return 0;
            if(common.size()>=2 && strength<recent+.09f) return 0;
            if(large>2 && strength<.64f) return 0;
            return core*.72f;
        }
        if(small>=3 && min(na,nb)<2 && strength<.47f) return 0;
        if(!substantial && (votes<2 || strength<.085f || !inside)) return 0;
        if(inside>=.82f*max(outside,reverse) && inside>=.12f &&
           (inside>=recent || (votes && partner>.52f) || (votes>=2 && links>=4)))
            return core*.95f;
        if(distant && links>=2 && (partner>.70f || rb || (votes>=2 && inside>.6f*distant))){
            if(strength<.125f && links<4) return 0;
            return core*.86f;
        }
        if(rb && reciprocal>.95f && common.size()*3<=size_t(large) && strength>.15f && links>=3) return core*.85f;
        return 0;
    }
};
void expand(Partition& p,const Scale& scale,const vector<float>& typical,const vector<Edge>& edges) {
    vector<Boundary> cross;
    for(int i=0;i<(int)edges.size();i++){
        auto& e=edges[i];
        if(p.par[e.a]!=p.par[e.b]) cross.push_back({0,0,i});
    }
    vector<int> used(db.size(),-1);
    for(int pass=0;pass<16 && !cross.empty();pass++){
        size_t m=0;
        for(auto x:cross){
            auto& e=edges[x.idx];
            int a=p.par[e.a],b=p.par[e.b];
            if(a!=b) cross[m++]={min(a,b),max(a,b),x.idx};
        }
        cross.resize(m);
        sort(cross.begin(),cross.end(),[](auto x,auto y){return x.a==y.a?x.b<y.b:x.a<y.a;});
        vector<size_t> starts;
        for(size_t i=0;i<m;i++){
            if(!i || cross[i].a!=cross[i-1].a || cross[i].b!=cross[i-1].b) starts.push_back(i);
        }
        starts.push_back(m);
        vector<Proposal> choices(starts.size()-1);
        #pragma omp parallel if(choices.size()>2000)
        {
            MergeEvidence test(p,scale,typical,edges);
            #pragma omp for schedule(dynamic,128)
            for(size_t i=0;i<choices.size();++i){
                auto first=&cross[starts[i]];
                choices[i]={test.evaluate(first->a,first->b,first,cross.data()+starts[i+1]),first->a,first->b};
            }
        }
        auto end=remove_if(choices.begin(),choices.end(),[](auto x){return !x.weight;});
        if(end==choices.begin()) break;
        sort(choices.begin(),end,[](auto x,auto y){
            if(x.weight!=y.weight)return x.weight>y.weight;
            return x.a==y.a?x.b<y.b:x.a<y.a;
        });
        for(auto it=choices.begin();it!=end;++it){
            int a=it->a,b=it->b;
            if(used[a]==pass || used[b]==pass) continue;
            p.join(a,b);
            used[a]=used[b]=pass;
        }
        p.compress();
    }
}
vector<int> partition(vector<Edge>& edges){
    Partition p(db.size());
    vector<float> typical;
    Scale scale;
    {
        Adjacency graph(edges);
        typical=compareHits(edges,graph);
        scale.estimate(edges);
        note("root distance x1000",1000*scale.root);
        cores(p,edges,typical,graph,scale.floorScore());
    }
    expand(p,scale,typical,edges);
    return move(p.par);
}
