// Paley(67), candidates H of size 14, degree >= 6 at every target.
// Normalize a high-degree target to 0 and one predecessor to -1.
// Every set H in question contains 11 players in pred(0) after normalization,
// so start with 11 such players and append 3 arbitrary remaining players.
#include <cstdint>
#include <cassert>
#include <cstdio>
#include <ctime>
#include <cstdlib>
using Mask = unsigned __int128;
constexpr int q=67;
constexpr Mask all=(Mask(1)<<q)-1;
constexpr Mask bit(int x){return Mask(1)<<x;}
Mask out[q],pred[q];
int inside[33];
unsigned long long nodes[15], steps[4];
int weight(Mask a){return __builtin_popcountll(a)+__builtin_popcountll(a>>64);}
int low(Mask a){return (uint64_t)a ? __builtin_ctzll(a) : 64+__builtin_ctzll(a>>64);}
void show(Mask a){for(int i=0;i<q;++i)if(a&bit(i))printf(" %d",i);puts("");}
struct Degrees{
    Mask d1,d2,d3,d4,d5,d6; // targets reached at least k times
    Degrees plus(Mask x)const{
        return {d1|x,d2|(x&d1),d3|(x&d2),d4|(x&d3),d5|(x&d4),d6|(x&d5)};
    }
};
bool covered(Mask a){
    for(int i=0;i<q;++i)for(int j=0;j<i;++j)
        if(!(a&pred[i]&pred[j]))return false;
    return true;
}
Mask common(Mask ava,Mask targets){
    while(targets&&ava){ava&=pred[low(targets)];targets&=targets-1;}
    return ava;
}
void finish(Mask a,Degrees d){
    if(d.d3!=all)return;
    ++steps[0];
    Mask first=common(all^a,all^d.d4);
    while(first){
        int x=low(first);first&=first-1;
        Mask need_both=all^(d.d5|(d.d4&out[x]));
        Mask second=common(first,need_both);
        if(!second)continue;
        ++steps[1];
        Mask need=all^(d.d6|(d.d5&out[x]));
        while(second){
            int y=low(second);second&=second-1;
            Mask third=common(second,need_both|(need&~out[y]));
            if(!third)continue;
            ++steps[2];
            while(third){
                int z=low(third);third&=third-1;
                ++steps[3];
                Mask h=a|bit(x)|bit(y)|bit(z);
                assert(weight(h)==14);
                for(int i=0;i<q;++i)assert(weight(h&pred[i])>=6);
                if(covered(h)){printf("Witness:");show(h);exit(1);}
            }
        }
    }
}
void search(int chosen,int start,Mask a,Degrees d){
    ++nodes[chosen];
    if(chosen==11){finish(a,d);return;}
    if((chosen==9&&d.d1!=all)||(chosen==10&&d.d2!=all))return;
    for(int i=start;i<=33-(11-chosen);++i){
        int x=inside[i];
        search(chosen+1,i+1,a|bit(x),d.plus(out[x]));
    }
}
int main(){
    for(int i=0;i<q;++i)for(int j=1;j<q;++j){
        int k=(i+j*j)%q;
        out[i]|=bit(k);
        pred[k]|=bit(i);
    }
    int t=0;
    for(int i=0;i<q;++i)if(pred[0]&bit(i))inside[t++]=i;
    assert(t==33 && inside[32]==q-1);
    // Put the fixed -1 first.
    inside[32]=inside[0];inside[0]=q-1;
    search(1,1,bit(q-1),Degrees{}.plus(out[q-1]));
    printf("Nodes by chosen count from 1 to 11:");
    for(int i=1;i<=11;++i)printf(" %llu",nodes[i]);
    printf("\n11-subsets reaching each target at least 3 times: %llu\n",steps[0]);
    printf("Branches with a possible second player: %llu\n",steps[1]);
    printf("Branches with a possible third player: %llu\n",steps[2]);
    printf("14-sets reaching each target at least 6 times (with multiplicity): %llu\n",steps[3]);
    puts("No transversal found.");
}
