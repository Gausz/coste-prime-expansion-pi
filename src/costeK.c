// Expansion de Coste de pi-3 (OEIS A079366): calculo CERTIFICADO, recursivo ("divide y venceras").
// pi-3 esta en [lo/2^B, hi/2^B] (cotas rigurosas de MPFR con redondeo dirigido).
// Nivel con precision S: se trunca el intervalo a sus S/2 bits altos (el intervalo truncado CONTIENE
// al original), se resuelve recursivamente, y la transformacion compuesta x -> A*x - C se aplica de golpe
// al intervalo completo con multiplicacion rapida. Cada termino que se emite es valido para todo el
// intervalo, luego es correcto para pi-3 (demostrado). Coste casi lineal: O(M(B) log B).
// Uso: ./costeK CONSTANTE BITS nombre -> nombre_primeros.txt (2000 primeros), nombre_records.txt
// CONSTANTE: pi3 e2 sqrt2 pi2 phi gamma cbrt2 sqrt3 catalan pie invpi inve
//      ./turbo BITS nombre -n     -> igual pero sin guardar los terminos (solo records y recuento)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <gmp.h>
#include <mpfr.h>

#define BASE 4096
static FILE *ft, *fr; static long long n=0; static unsigned long long best=0; static time_t t0;
static int guardar=1;

static int primo(unsigned long long m){ if(m<2)return 0; if(m%2==0) return m==2;
  for(unsigned long long d=3;d*d<=m;d+=2) if(m%d==0) return 0; return 1; }

static void emitir(unsigned long long p){
  n++; if(n<=2000) fprintf(ft,"%llu\n",p); if(n==2000) fflush(ft);
  if(n%5000000==0){ fprintf(stderr,"[%lds] %lld terminos\n",(long)(time(NULL)-t0),n); fflush(stderr); fflush(ft);}
  if(p>best){ best=p; fprintf(fr,"%lld %llu\n",n,p); fflush(fr);
    printf("[%lds] record certificado en posicion %lld: %llu\n",(long)(time(NULL)-t0),n,p); fflush(stdout);}
}

// Un paso directo sobre [L,H]/2^S. Devuelve el primo (0 si el intervalo no lo determina).
static unsigned long long paso(mpz_t L, mpz_t H, long S){
  static int ini=0; static mpz_t t,num,q1,q2,P1,P2; if(!ini){mpz_inits(t,num,q1,q2,P1,P2,NULL);ini=1;}
  if(mpz_sgn(L)<=0) return 0;
  long sh=(long)mpz_sizeinbase(L,2)-128; if(sh<0)sh=0;
  if(S-sh<0) return 0;
  mpz_set_ui(num,1); mpz_mul_2exp(num,num,S-sh);
  mpz_tdiv_q_2exp(t,H,sh); mpz_add_ui(t,t,1); mpz_fdiv_q(q1,num,t);
  mpz_tdiv_q_2exp(t,L,sh); if(mpz_sgn(t)==0) return 0; mpz_fdiv_q(q2,num,t);
  mpz_nextprime(P1,q1); mpz_nextprime(P2,q2);
  if(mpz_cmp(P1,P2)!=0) return 0;
  if(mpz_sizeinbase(P1,2)>62){fprintf(stderr,"termino enorme (>2^62), paro\n"); exit(4);}
  unsigned long long p=mpz_get_ui(P1), a=mpz_get_ui(q1)+1;
  for(unsigned long long c=a;c<p;c++) if(primo(c)){fprintf(stderr,"ERROR primo saltado %llu\n",c);exit(3);}
  if(!primo(p)){fprintf(stderr,"ERROR %llu no primo\n",p);exit(3);}
  return p;
}

// Procesa todos los terminos que determina [L,H]/2^S. Actualiza L,H y devuelve A,C (x_nuevo = A x - C).
static long long nivel(mpz_t L, mpz_t H, long S, mpz_t A, mpz_t C, int top){
  long long cnt=0; mpz_set_ui(A,1); mpz_set_ui(C,0);
  mpz_t L2,H2,A1,C1,tmp; mpz_inits(L2,H2,A1,C1,tmp,NULL);
  for(;;){
    if(mpz_sgn(L)<=0) break;
    long long k=0;
    if(S>BASE){
      long sub=S/2, s=S-sub;
      mpz_tdiv_q_2exp(L2,L,s); mpz_tdiv_q_2exp(H2,H,s); mpz_add_ui(H2,H2,1);
      k=nivel(L2,H2,sub,A1,C1,0);
    }
    if(k==0){ // paso directo a esta precision
      unsigned long long p=paso(L,H,S); if(!p) break;
      emitir(p); k=1; mpz_set_ui(A1,p); mpz_set_ui(C1,1);
    }
    cnt+=k;
    mpz_mul_2exp(tmp,C1,S);
    mpz_mul(L,L,A1); mpz_sub(L,L,tmp);
    mpz_mul(H,H,A1); mpz_sub(H,H,tmp);
    mpz_mul(A,A,A1); mpz_mul(C,C,A1); mpz_add(C,C,C1);
  }
  mpz_clears(L2,H2,A1,C1,tmp,NULL);
  return cnt;
}


// Cotas rigurosas: x en [xd, xu] con redondeo dirigido de MPFR en cada paso (todas las constantes estan en (0,1)).
static const char*K;
static void constante(mpfr_t r, int up){
  mpfr_rnd_t R=up?MPFR_RNDU:MPFR_RNDD, Rc=up?MPFR_RNDD:MPFR_RNDU; mpfr_prec_t pr=mpfr_get_prec(r);
  mpfr_t t; mpfr_init2(t,pr);
  if(!strcmp(K,"pi3")){ mpfr_const_pi(r,R); mpfr_sub_ui(r,r,3,R); }
  else if(!strcmp(K,"e2")){ mpfr_set_ui(t,1,R); mpfr_exp(r,t,R); mpfr_sub_ui(r,r,2,R); }
  else if(!strcmp(K,"sqrt2")){ mpfr_sqrt_ui(r,2,R); mpfr_sub_ui(r,r,1,R); }
  else if(!strcmp(K,"pi2")){ mpfr_const_pi(r,R); mpfr_sqr(r,r,R); mpfr_sub_ui(r,r,9,R); }
  else if(!strcmp(K,"phi")){ mpfr_sqrt_ui(r,5,R); mpfr_sub_ui(r,r,1,R); mpfr_div_2ui(r,r,1,R); }
  else if(!strcmp(K,"gamma")){ mpfr_const_euler(r,R); }
  else if(!strcmp(K,"cbrt2")){ mpfr_set_ui(t,2,R); mpfr_cbrt(r,t,R); mpfr_sub_ui(r,r,1,R); }
  else if(!strcmp(K,"sqrt3")){ mpfr_sqrt_ui(r,3,R); mpfr_sub_ui(r,r,1,R); }
  else if(!strcmp(K,"catalan")){ mpfr_const_catalan(r,R); }
  else if(!strcmp(K,"pie")){ mpfr_set_ui(t,1,Rc); mpfr_exp(t,t,Rc); mpfr_const_pi(r,R); mpfr_sub(r,r,t,R); }
  else if(!strcmp(K,"invpi")){ mpfr_const_pi(t,Rc); mpfr_ui_div(r,1,t,R); }
  else if(!strcmp(K,"inve")){ mpfr_set_si(t,-1,R); mpfr_exp(r,t,R); }
  else { fprintf(stderr,"constante desconocida %s\n",K); exit(1); }
  mpfr_clear(t);
}
int main(int argc,char**argv){
  if(argc<4){fprintf(stderr,"uso: %s CONSTANTE BITS nombre\n",argv[0]);return 1;}
  K=argv[1]; argv++; argc--;
  long B=atol(argv[1]);
  char fn[512]; sprintf(fn,"%s_primeros.txt",argv[2]); ft=fopen(fn,"w");
  sprintf(fn,"%s_records.txt",argv[2]); fr=fopen(fn,"w");
  t0=time(NULL);
  mpz_t lo,hi,A,C; mpz_inits(lo,hi,A,C,NULL);
  char pf[600]; sprintf(pf,"cotas_%s_%ld.bin",K,B); FILE*pif=fopen(pf,"rb");
  if(pif){ mpz_inp_raw(lo,pif); mpz_inp_raw(hi,pif); fclose(pif); fprintf(stderr,"cotas de pi leidas de %s\n",pf); } else
  { mpfr_t p; mpfr_init2(p,B+64);
    // Extraccion POR TROZOS: mpfr_get_z falla en silencio por encima de ~2^30 bits.
    // lo = floor(pd*2^B), hi = floor(pu*2^B)+1, con pd <= pi-3 <= pu (redondeo dirigido de MPFR).
    for(int lado=0; lado<2; lado++){
      mpz_ptr dst = lado? hi : lo; mpfr_rnd_t rd = lado? MPFR_RNDU : MPFR_RNDD;
      constante(p,lado);
      mpz_t d; mpz_init(d); mpz_set_ui(dst,0); long r=B;
      while(r>0){ long c = r < (1L<<28) ? r : (1L<<28);
        mpfr_mul_2ui(p,p,c,MPFR_RNDN);            // exacto (potencia de 2)
        mpfr_get_z(d,p,MPFR_RNDD);                 // parte entera: < 2^c
        if(mpfr_sub_z(p,p,d,MPFR_RNDN)!=0){ fprintf(stderr,"ERROR resta inexacta\n"); exit(6);}  // exacto
        mpz_mul_2exp(dst,dst,c); mpz_add(dst,dst,d); r-=c; }
      if(lado) mpz_add_ui(hi,hi,1);
      mpz_clear(d);
    }
    mpfr_clear(p); mpfr_free_cache();
    pif=fopen(pf,"wb"); if(pif){ mpz_out_raw(pif,lo); mpz_out_raw(pif,hi); fclose(pif);} }
  if((long)mpz_sizeinbase(lo,2) < B-8 || mpz_cmp(lo,hi)>=0){ fprintf(stderr,"ERROR: cotas de pi incorrectas (%zu bits); B demasiado grande para MPFR/GMP (usa B < 2^31)\n",mpz_sizeinbase(lo,2)); return 5; }
  fprintf(stderr,"[%lds] pi listo (%zu bits)\n",(long)(time(NULL)-t0),mpz_sizeinbase(lo,2));
  nivel(lo,hi,B,A,C,1);
  printf("FIN: %lld terminos CERTIFICADOS en %lds\n",n,(long)(time(NULL)-t0));
  fclose(ft); fclose(fr); return 0;
}
