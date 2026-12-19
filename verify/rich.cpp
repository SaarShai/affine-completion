// Exhaust all direction sets through a fixed triangle, with no additivity assumed.
// Field order p^e = 25, 27, 9 or 16. Polynomial basis in base p, x^e = relation.
#include <array>
#include <bit>
#include <cassert>
#include <cstdio>
#include <cstdint>
#include <algorithm>
#include <map>
#include <vector>
using namespace std;
using Mask=uint32_t;
constexpr int MAX=729;
Mask slope[MAX][MAX];
template<int p,int q,int relation> struct Plane{
    int add[q][q],mul[q][q],neg[q],inverse[q];
    int sum(int x,int y){return add[x%q][y%q]+q*add[x/q][y/q];}
    int scale(int x,int a){return mul[x%q][a]+q*mul[x/q][a];}
    int tri[3]={0,1,q};
    Mask need[MAX]{};
    vector<int> ray[q+1];
    map<pair<int,int>,int> shapes;
    long sets=0,cores=0,extraneous=0,checked=0;
    int k,field[q];
    Plane(){
        for(int i=0;i<q;i++)for(int j=0;j<q;j++){
            int a=0;
            for(int s=1;s<q;s*=p)a+=((i/s%p+j/s%p)%p)*s;
            add[i][j]=a;if(!a)neg[i]=j;
        }
        for(int i=0;i<q;i++)for(int j=0;j<q;j++){
            int a=0,x=i;
            for(int y=j;y;y/=p){
                for(int t=0;t<y%p;t++)a=add[a][x];
                int carry=x/(q/p);x=x*p%q;
                for(int t=0;t<carry;t++)x=add[x][relation];
            }
            mul[i][j]=a;if(a==1)inverse[i]=j;
        }
        for(int i=1;i<q;i++)assert(mul[i][inverse[i]]==1);
        for(int i=0;i<q*q;i++)for(int j=0;j<q*q;j++){
            int x=add[i%q][neg[j%q]],y=add[i/q][neg[j/q]];
            slope[i][j]=i==j?0:1u<<(x?mul[y][inverse[x]]:q);
        }
        for(int i=1;i<q*q;i++){
            for(int v:tri)need[i]|=slope[i][v];
            ray[countr_zero(slope[i][0])].push_back(i);
        }
    }
    // V must be a field-linear completion. Verify it without the theorem.
    void certify(const int *A,int n,Mask D,int raw){
        bool in[MAX]{};
        for(int i=0;i<n;i++)in[A[i]]=true;
        int r=q+1;
        for(int i=0;i<n;i++){
            Mask seen=0;int counts[q+1]{};
            for(int j=0;j<n;j++)if(i!=j){
                Mask d=slope[A[i]][A[j]];assert(d&D);
                seen|=d;counts[countr_zero(d)]++;
                assert(in[sum(A[i],A[j])]);
            }
            assert(seen==D);
            for(auto c:counts)if(c)r=min(r,c+1);
        }
        k=0;
        for(int x=0;x<q;x++){
            bool ok=true;
            for(int i=0;i<n;i++)ok&=in[scale(A[i],x)];
            if(ok)field[k++]=x;
        }
        assert(k==r&&k>=3);
        // Any viable U contains the frame. Generate V using the frame and
        // forced triples on 3-point lines. Check every possible outsider.
        bool forced[MAX]{};for(int x:tri)forced[x]=true;
        bool change=true;
        while(change){
            change=false;
            for(int i=0;i<n;i++)if(forced[A[i]])for(Mask z=D;z;z&=z-1){
                Mask d=z&-z;int cnt=0,b[2]{};
                for(int j=0;j<n;j++)if(slope[A[i]][A[j]]==d){
                    if(cnt<2)b[cnt]=A[j];
                    cnt++;
                }
                if(cnt==2)for(int v:b)if(!forced[v]){change=true;forced[v]=true;}
            }
        }
        int f=0;for(int i=0;i<n;i++)f+=forced[A[i]];
        for(int x=0;x<q*q;x++)if(!in[x]&&!(need[x]&~D)){
            bool excluded=false;
            for(int i=0;i<n;i++)if(forced[A[i]]&&!(slope[x][A[i]]&D))excluded=true;
            assert(excluded);
        }
        // A subplane is spanned by the unit frame. If the core is larger
        // we require that all points are already forced into U.
        assert(n==k*k||n==f);
        if(n==k*k){
            // All lines have size k. Thus r(U)=k implies full core.
            for(int i=0;i<k;i++)for(int j=0;j<k;j++)assert(in[field[i]+q*field[j]]);
        }
        shapes[{popcount(D),n}]++;checked++;
        if(raw>n)extraneous++;
    }
    void visit(Mask D){
        sets++;int a[MAX],n=1;a[0]=0;
        for(Mask z=D;z;z&=z-1){
            int before=n;
            for(int x:ray[countr_zero(z)])if(!(need[x]&~D))a[n++]=x;
            if(n-before<2)return;
        }
        int raw=n;bool change=true;
        while(change){
            change=false;
            for(int i=0;i<n;i++){
                Mask once=0,twice=0;
                for(int j=0;j<n;j++){
                    Mask d=slope[a[i]][a[j]];
                    twice|=once&d;once|=d;
                }
                if((twice&D)!=D){
                    if(a[i]==0||a[i]==1||a[i]==q)return;
                    a[i--]=a[--n];change=true;
                    if(n<2*popcount(D)+1)return;
                }
            }
        }
        cores++;
        certify(a,n,D,raw);
    }
    void enumD(Mask D,Mask rest){
        visit(D);
        if(popcount(D)==(q-1)/2)return;
        for(;rest;rest&=rest-1)enumD(D|(rest&-rest),rest&(rest-1));
    }
    void run(){
        Mask d=need[1]|need[q];assert(popcount(d)==3);
        enumD(d,((1u<<(q+1))-1)^d);
        printf("q=%d directions tested %ld cores %ld checked %ld with extraneous candidates %ld\n",q,sets,cores,checked,extraneous);
        for(auto [key,v]:shapes)printf("  slopes=%d points=%d cores=%d\n",key.first,key.second,v);
        fflush(stdout);
    }
};
int main(){
    Plane<3,9,2>().run();  // x^2=-1
    Plane<2,16,3>().run(); // x^4=x+1
    Plane<5,25,2>().run(); // x^2=2
    Plane<3,27,4>().run(); // x^3=x+1
}
