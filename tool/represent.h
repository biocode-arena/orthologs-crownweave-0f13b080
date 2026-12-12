#pragma once
// Thin dense neighborhoods of very similar proteins before building the
// main word index. A center can claim at most one member of each proteome.
// Keep the actual scored matches for the subsequent grouping step.
struct SketchWord{
    uint32_t value;
    int position;
};
struct Posting{
    uint32_t key;
    int pos,id,next;
};
struct Similar{
    int id,a,b,count;
};

vector<int> representatives(vector<Edge>& leaves){
    int n=db.size();
    vector<int> centers;
    centers.reserve(n);
    if(genomes<24){
        for(int i=0;i<n;i++) centers.push_back(i);
        return centers;
    }
    Pattern pattern(9);
    int capacity=max(3,(genomes+17)/18);
    int bits=min(27,2+int(bit_width((unsigned)n)));
    uint32_t mask=(1u<<bits)-1;
    vector<int> head(mask+1,-1),size(n),assigned(n,-1);
    vector<Posting> entries;
    entries.reserve(6ull*n);
    for(int lo=0;lo<n;){
        int hi=lo+1;
        while(hi<n && db[hi].genome==db[lo].genome) ++hi;
        vector<vector<SketchWord>> sketches(hi-lo);
        vector<vector<Edge>> matches(hi-lo);
        #pragma omp parallel
        {
            vector<Similar> cand;
            vector<SketchWord> words;
            #pragma omp for schedule(dynamic,32)
            for(int i=lo;i<hi;i++){
                auto& q=db[i]; words.clear();
                pattern.scan(q,[&](uint32_t k,int a){words.push_back({k,a});});
                auto less=[](auto x,auto y){return x.value!=y.value?x.value<y.value:x.position<y.position;};
                size_t top=min<size_t>(40,words.size());
                if(top<words.size()) nth_element(words.begin(),words.begin()+top,words.end(),less);
                sort(words.begin(),words.begin()+top,less);
                auto& sketch=sketches[i-lo];
                sketch.reserve(top);
                cand.clear();
                for(size_t a=0;a<top;a++){
                    auto word=words[a];
                    if(a && word.value==words[a-1].value) continue;
                    sketch.push_back(word);
                    int limit=32;
                    for(int j=head[word.value&mask];j>=0 && limit--;j=entries[j].next){
                        auto& post=entries[j];
                        if(post.key!=word.value || size[post.id]>=capacity) continue;
                        int b=db[post.id].len();
                        if(min(q.len(),b)<.79f*max(q.len(),b)) continue;
                        cand.push_back({post.id,word.position,post.pos,1});
                    }
                }
                if(cand.empty()) continue;
                sort(cand.begin(),cand.end(),[](auto& x,auto& y){
                    return x.id!=y.id?x.id<y.id:x.a<y.a;
                });
                int k=0;
                for(auto x:cand){
                    if(!k || cand[k-1].id!=x.id) cand[k++]=x;
                    else ++cand[k-1].count;
                }
                cand.resize(k);
                auto better=[](auto x,auto y){return x.count!=y.count?x.count>y.count:x.id<y.id;};
                partial_sort(cand.begin(),cand.begin()+min(k,5),cand.end(),better);
                for(int j=0;j<min(k,5);j++){
                    auto [id,a,b,hits]=cand[j];
                    if(hits*4<cand[0].count) break;
                    auto& t=db[id];
                    Anchor h;
                    screen(q.data(),t.data(),a,b,pattern.width,42,h);
                    if(!h.score) continue;
                    int len=h.right-h.left;
                    Stretch v={h.score,len,len};
                    if(len<.96f*min(q.len(),t.len()) || h.score<.66f*min(q.self,t.self))
                        v=anchored<32>(q,t,h.x,h.y);
                    float s=v.score/sqrtf(float(q.self)*t.self);
                    float c=sqrtf(float(v.q)*v.t/(float(q.len())*t.len()));
                    if(s>=.68f && c>=.83f) matches[i-lo].push_back({i,id,s,c});
                }
            }
        }
        vector<Edge> offers;
        for(auto& v:matches) offers.insert(offers.end(),v.begin(),v.end());
        sort(offers.begin(),offers.end(),[](auto& a,auto& b){
            if(a.s!=b.s) return a.s>b.s;
            return a.a!=b.a?a.a<b.a:a.b<b.b;
        });
        for(auto& e:offers){
            if(assigned[e.a]>=0 || assigned[e.b]>=lo) continue;
            assigned[e.a]=e.b;
            assigned[e.b]=e.a;
            ++size[e.b];
            leaves.push_back(e);
        }
        for(int i=lo;i<hi;i++){
            if(assigned[i]>=0) continue;
            centers.push_back(i);
            size[i]=1;
            for(auto [key,pos]:sketches[i-lo]){
                int& slot=head[key&mask];
                if(entries.size()>=INT32_MAX) break;
                entries.push_back({key,pos,i,slot});
                slot=int(entries.size()-1);
            }
        }
        lo=hi;
    }
    note("centers",centers.size());
    return centers;
}
