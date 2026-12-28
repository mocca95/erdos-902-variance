// Exact search for transversals of the Paley(67) common-predecessor sets.
// Compile with clang++ -O3 -std=c++17 tau67.cpp -o tau67 ; run ./tau67
// Zero-based players. v beats w if w-v is a nonzero square modulo 67.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <vector>

using Mask = unsigned __int128;
using Choice = uint64_t;
constexpr int q=67;
constexpr Mask all=(Mask(1)<<q)-1;
constexpr Mask bit(int x){return Mask(1)<<x;}
Mask out[q],pred[q];
int outside[34],norm[q];
std::vector<Mask> seeds;
uint64_t nodes[12],raw[6];
Choice leaves[12][q*q];
constexpr Choice pool=(Choice(1)<<34)-1;
Mask seed,solution;
int limit;
int weight(Mask a){return __builtin_popcountll(a)+__builtin_popcountll(a>>64);}
void show(Mask a){for(int i=0;i<q;++i)if(a&bit(i))printf(" %d",i);puts("");}

void gen(int k, int start, Mask a, Mask wins){
    if(wins==all){
        ++raw[k];
        if(k!=5){puts("unexpected small dominating set");exit(2);}
        // Among all scalar multiples containing -1, keep the smallest mask.
        for(int i=1;i<q;++i)if(a&bit(i)){
            Mask b=0;
            for(int j=1;j<q;++j)if(a&bit(j))b|=bit(j*norm[i]%q);
            if(b<a)return;
        }
        seeds.push_back(a);
        return;
    }
    if(k==5)return;
    for(int i=start;i<q-1;++i)if(pred[0]&bit(i))
        gen(k+1,i+1,a|bit(i),wins|out[i]);
}

bool finish(Choice chosen){
    solution=seed;
    for(int i=0;i<34;++i)if(chosen>>i&1)solution|=bit(outside[i]);
    assert(weight(solution)<=limit && (solution&pred[0])==seed);
    for(int i=0;i<q;++i)for(int j=0;j<i;++j)
        assert(solution&pred[i]&pred[j]);
    return true;
}

bool search(int left, int n, Choice available, Choice chosen){
    ++nodes[left];
    if(n==0)return finish(chosen);
    Choice* req=leaves[left];
    if(left==1){
        for(int i=0;i<n;++i)if(!(available &= req[i]))return false;
        return finish(chosen|(available&-available));
    }
    // Partition completions according to their first player hitting req[0].
    Choice options=req[0]&available;
    while(options){
        Choice x=options&-options;
        options-=x;
        available^=x;
        int m=0;
        Choice* next=leaves[left-1];
        for(int i=1;i<n;++i)if(!(x&req[i])){
            if(!(available&req[i])){m=-1;break;}
            next[m++]=req[i];
        }
        if(m>=0&&search(left-1,m,available,chosen|x))return true;
    }
    return false;
}
bool test(Mask a){
    seed=a;
    Choice suppliers[q]={};
    for(int i=0;i<q;++i)for(int k=0;k<34;++k)
        if(pred[i]&bit(outside[k]))suppliers[i]|=Choice(1)<<k;
    Choice* req=leaves[limit-5];
    int n=0;
    for(int i=0;i<q;++i)for(int j=0;j<i;++j)
        if(!(a&pred[i]&pred[j]))req[n++]=suppliers[i]&suppliers[j];
    std::stable_sort(req,req+n,[](Choice a,Choice b){return __builtin_popcountll(a)<__builtin_popcountll(b);});
    return search(limit-5,n,pool,0);
}

int main(int argc,char**argv){
    limit=argc>1?atoi(argv[1]):14;
    if(limit<6||limit>16)return 2;
    for(int i=0;i<q;++i)for(int j=1;j<q;++j){
        int k=(i+j*j)%q;
        out[i]|=bit(k);
        pred[k]|=bit(i);
    }
    int t=0;
    for(int i=0;i<q;++i){
        if(!(pred[0]&bit(i)))outside[t++]=i;
        for(int j=1;j<q;++j)if(i*j%q==q-1)norm[i]=j;
        assert(weight(pred[i])==33 && weight(out[i])==33);
        for(int j=0;j<i;++j)assert(weight(out[i]&out[j])==16);
    }
    assert(t==34);
    gen(1,1,bit(q-1),out[q-1]);
    printf("Dominating subsets of pred[0] containing -1, sizes 1 through 5:");
    for(int i=1;i<=5;++i)printf(" %llu",(unsigned long long)raw[i]);
    printf("\nNormalized sets of size 5: %zu\n",seeds.size());fflush(stdout);
    int processed=0;bool found=false;
    for(Mask a:seeds){
        ++processed;
        if(test(a)){found=true;break;}
        if(processed%100==0){fprintf(stderr,"%d seeds, %.2fs CPU\n",processed,(double)clock()/CLOCKS_PER_SEC);}
    }
    printf("Bound %d, processed %d seeds, found %d\n",limit,processed,(int)found);
    printf("Nodes by remaining budget, from %d down to 1:",limit-5);
    for(int i=limit-5;i>=1;--i)printf(" %llu",(unsigned long long)nodes[i]);
    puts("");
    if(found){printf("Witness:");show(solution);}
}
