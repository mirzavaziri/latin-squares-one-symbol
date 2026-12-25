#include <stdio.h>
#include <stdlib.h>
#include <string.h>
// reduced Latin squares; statistic = total row cycles over all pairs of rows
int n,L[8][8],inv[8][8],col[8],full;long long H[200],P[8],N,ham;
static int cyc(int r,int s){int seen=0,c=0;for(int j=0;j<n;j++)if(!(seen>>j&1)){c++;int k=j;while(!(seen>>k&1)){seen|=1<<k;k=inv[r][L[s][k]];}}return c;}
static void row(int r,int tot);
static void cell(int r,int j,int used,int tot){
 if(j==n){for(int i=0;i<r;i++)tot+=cyc(i,r);row(r+1,tot);return;}
 int m=full&~used&~col[j];while(m){int b=m&-m;m^=b;int v=__builtin_ctz(b);L[r][j]=v;inv[r][v]=j;col[j]|=b;cell(r,j+1,used|b,tot);col[j]^=b;inv[r][v]=j;}}
static void row(int r,int tot){
 if(r==n){H[tot]++;N++;for(int i=0;i<n;i++)for(int k=i+1;k<n;k++)P[cyc(i,k)]++;return;}
 L[r][0]=r;inv[r][r]=0;col[0]|=1<<r;cell(r,1,1<<r,tot);col[0]^=1<<r;}
int main(int a,char**v){n=atoi(v[1]);full=(1<<n)-1;for(int j=0;j<n;j++){L[0][j]=j;inv[0][j]=j;col[j]=1<<j;}
 row(1,0);printf("n=%d reduced=%lld\n",n,N);for(int i=0;i<200;i++)if(H[i])printf(" %d:%lld",i,H[i]);
 printf("\n pairs by cycles:");double e=0,d=0,q=n*(n-1)/2.;for(int c=1;c<8;c++)if(P[c]){printf(" %d:%lld",c,P[c]);e+=c*P[c]/(q*N);d+=P[c]/(q*N)/(1<<c);}
 double f=1;for(int i=2;i<=n;i++)f*=i;double Ln=f*f/n*N;printf("\n mean cycles/pair %.5f  L_n*E2^-c = %.1f\n",e,Ln*d);}
