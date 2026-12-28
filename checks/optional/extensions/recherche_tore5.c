/* Recherche exhaustive des maximiseurs de E(z) = somme_{i<j} Re(conj(U_ij) conj(z_i) z_j) + somme Re(conj(f_i) z_i) sur le tore a cinq phases.
   Entree standard : 20 reels (U, parties reelles puis imaginaires, paires lexicographiques), 10 reels (f), nombre n de centres, demi-cote R, borne basse b du maximum, puis 5n angles.
   1. Sur chaque cube N_v de demi-cote R centre en un maximum local approche, la hessienne est definie negative : E y est strictement concave, donc un seul point critique au plus.
   2. Tout le reste du tore est couvert par des cubes ou bien E < b, ou bien le gradient ne s'annule pas. Aucun maximiseur global n'y est.
   Bornes de Taylor a reste explicite. Toutes les comparaisons gardent une marge de 1e-9, bien au-dessus des erreurs d'arrondi (une centaine d'operations sur des nombres de taille au plus 60). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define M 1e-9
static double Ur[10],Ui[10],Ua[10],fr[5],fi[5],fa[5],C[64][5],R,b,S2,row[5],T3; static int n,I[10],J[10]; static long long tot=0,parE=0,parG=0,dans=0,nd=0; static double pire=-1e300; static int prof=0;
static void evalue(const double*t,double*v,double*g,double H[5][5]){double c[5],s[5];int i,k;*v=0;for(i=0;i<5;i++){c[i]=cos(t[i]);s[i]=sin(t[i]);}
 memset(H,0,25*sizeof(double));for(i=0;i<5;i++){double re=fr[i]*c[i]+fi[i]*s[i],im=fr[i]*s[i]-fi[i]*c[i];*v+=re;g[i]=-im;H[i][i]=-re;}
 for(k=0;k<10;k++){int a=I[k],d=J[k];double pr=c[a]*c[d]+s[a]*s[d],pi=c[a]*s[d]-s[a]*c[d],re=Ur[k]*pr+Ui[k]*pi,im=Ur[k]*pi-Ui[k]*pr;*v+=re;g[d]-=im;g[a]+=im;H[a][a]-=re;H[d][d]-=re;H[a][d]+=re;H[d][a]+=re;}}
static double ecart(double x){x=fmod(x,2*M_PI);if(x>M_PI)x-=2*M_PI;if(x<-M_PI)x+=2*M_PI;return fabs(x);}
static int negdef(double H[5][5],double mu){double A[5][5];int i,j,k;for(i=0;i<5;i++)for(j=0;j<5;j++)A[i][j]=-H[i][j]-(i==j?mu:0);
 for(k=0;k<5;k++){if(A[k][k]<=M)return 0;for(i=k+1;i<5;i++){double l=A[i][k]/A[k][k];for(j=k;j<5;j++)A[i][j]-=l*A[k][j];}}return 1;}
static int cube(const double*t,double h,int p){double v,g[5],H[5][5];int i,j,k;tot++;if(p>prof)prof=p;
 for(k=0;k<n;k++){for(i=0;i<5;i++)if(ecart(t[i]-C[k][i])+h>R-M)break;if(i==5){dans++;return 1;}}
 evalue(t,&v,g,H);double q=0,l=0;for(i=0;i<5;i++){l+=fabs(g[i]);if(H[i][i]>0)q+=H[i][i];for(j=0;j<5;j++)if(j!=i)q+=fabs(H[i][j]);}
 double e2=0.5*h*h*S2,e3=0.5*h*h*q+h*h*h*T3/6;double ub=v+h*l+(e2<e3?e2:e3);
 if(ub<b-M){parE++;if(ub>pire)pire=ub;return 1;}
 for(i=0;i<5;i++){double r1=h*row[i],r2=0;for(j=0;j<5;j++)r2+=fabs(H[i][j]);r2=h*r2+0.5*h*h*(4*row[i]);if(fabs(g[i])>(r1<r2?r1:r2)+M){parG++;return 1;}}
 if(p>=13){printf("echec : cube de demi-cote %g non resolu, E = %.9f, angles %f %f %f %f %f\n",h,v,t[0],t[1],t[2],t[3],t[4]);return 0;}
 for(k=0;k<32;k++){double u[5];for(i=0;i<5;i++)u[i]=t[i]+((k>>i)&1?0.5:-0.5)*h;if(!cube(u,h/2,p+1))return 0;}return 1;}
static int concave(const double*t,double h,int p,double w){double v,g[5],H[5][5];int k,i;evalue(t,&v,g,H);nd++;if(negdef(H,h*w))return 1;if(p>=8)return 0;
 for(k=0;k<32;k++){double u[5];for(i=0;i<5;i++)u[i]=t[i]+((k>>i)&1?0.5:-0.5)*h;if(!concave(u,h/2,p+1,w))return 0;}return 1;}
int main(void){int i,j,k=0;for(i=0;i<5;i++)for(j=i+1;j<5;j++){I[k]=i;J[k]=j;k++;}
 for(i=0;i<10;i++)if(scanf("%lf",Ur+i)!=1)return 2;for(i=0;i<10;i++)if(scanf("%lf",Ui+i)!=1)return 2;for(i=0;i<5;i++)if(scanf("%lf",fr+i)!=1)return 2;for(i=0;i<5;i++)if(scanf("%lf",fi+i)!=1)return 2;
 if(scanf("%d %lf %lf",&n,&R,&b)!=3||n>64)return 2;for(k=0;k<n;k++)for(i=0;i<5;i++)if(scanf("%lf",&C[k][i])!=1)return 2;
 double w=0;for(k=0;k<10;k++)Ua[k]=hypot(Ur[k],Ui[k])*(1+1e-12);for(i=0;i<5;i++)fa[i]=hypot(fr[i],fi[i])*(1+1e-12);
 /* somme des |H_ij| <= 4 somme |U| + somme |f| ; ligne i : 2 somme_j |U_ij| + |f_i| ; derivees troisiemes : 8 somme |U| + somme |f| */
 S2=T3=0;for(k=0;k<10;k++){S2+=4*Ua[k];T3+=8*Ua[k];}for(i=0;i<5;i++){S2+=fa[i];T3+=fa[i];row[i]=fa[i];}for(k=0;k<10;k++){row[I[k]]+=2*Ua[k];row[J[k]]+=2*Ua[k];}
 /* sur un cube de demi-cote h, -H varie au plus de h (2 lambda_max(laplacien de |U|) + max |f|) <= h (4 max_i somme_j |U_ij| + max |f|) */
 double m1=0,m2=0;for(i=0;i<5;i++){double s=0;for(k=0;k<10;k++)if(I[k]==i||J[k]==i)s+=Ua[k];if(s>m1)m1=s;if(fa[i]>m2)m2=fa[i];}w=4*m1+m2;
 for(k=0;k<n;k++)if(!concave(C[k],R,0,w)){printf("echec : concavite sur le cube %d\n",k);return 1;}
 int G=16;double h=M_PI/G*(1+1e-12),t[5];int a[5];for(long long c=0;c<(long long)G*G*G*G*G;c++){long long x=c;for(i=0;i<5;i++){a[i]=x%G;x/=G;t[i]=(2*a[i]+1)*M_PI/G;}if(!cube(t,h,0))return 1;}
 printf("complet : %lld cubes, %lld ecartes par la hauteur, %lld par le gradient, %lld dans les cubes concaves, profondeur %d ; %lld tests de concavite\n",tot,parE,parG,dans,prof,nd);return 0;}
