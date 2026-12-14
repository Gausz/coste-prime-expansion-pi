// Expansion de Coste de pi-3 (OEIS A079366): calculo RAPIDO y CERTIFICADO a la vez.
// pi-3 esta en [lo/2^B, hi/2^B] (cotas rigurosas de MPFR con redondeo dirigido).
// Por bloques: con los ~M bits altos del intervalo se calculan (con aritmetica de intervalos)
// todos los terminos que ese intervalo truncado determina sin ambiguedad; luego la
// transformacion compuesta x -> A*x - C (A = producto de los primos del bloque) se aplica
// de golpe a lo y hi completos con multiplicacion rapida de GMP. Todo es exacto: cada
// termino emitido es correcto para cualquier x del intervalo, luego para pi-3.
// Uso: ./rapido BITS nombre [M]
//   Escribe nombre_terminos.txt y nombre_records.txt. Termina cuando el intervalo ya no determina mas terminos.
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <gmp.h>
#include <mpfr.h>

static int primo(unsigned long long n){ if(n<2)return 0; if(n%2==0) return n==2;
  for(unsigned long long d=3;d*d<=n;d+=2) if(n%d==0) return 0; return 1; }

int main(int argc,char**argv){
  if(argc<3){fprintf(stderr,"uso: %s BITS nombre [M]\n",argv[0]);return 1;}
  long B=atol(argv[1]); long M=argc>3?atol(argv[3]):65536;
  char fn[512]; sprintf(fn,"%s_terminos.txt",argv[2]); FILE*ft=fopen(fn,"w");
  sprintf(fn,"%s_records.txt",argv[2]); FILE*fr=fopen(fn,"w");
  time_t t0=time(NULL);
  mpz_t lo,hi,one; mpz_inits(lo,hi,one,NULL); mpz_set_ui(one,1); mpz_mul_2exp(one,one,B);
  { mpfr_t p; mpfr_init2(p,B+64);
    mpfr_const_pi(p,MPFR_RNDD); mpfr_sub_ui(p,p,3,MPFR_RNDD); mpfr_mul_2si(p,p,B,MPFR_RNDD); mpfr_get_z(lo,p,MPFR_RNDD);
    mpfr_const_pi(p,MPFR_RNDU); mpfr_sub_ui(p,p,3,MPFR_RNDU); mpfr_mul_2si(p,p,B,MPFR_RNDU); mpfr_get_z(hi,p,MPFR_RNDU);
    mpfr_clear(p); }
  fprintf(stderr,"[%lds] pi listo\n",(long)(time(NULL)-t0));
  mpz_t L,H,os,A,C,t,num,q1,q2,P1,P2,best,tmp; mpz_inits(L,H,os,A,C,t,num,q1,q2,P1,P2,best,tmp,NULL);
  unsigned long long *blk=malloc(sizeof(unsigned long long)*(M+16)); // terminos del bloque
  long n=0, bloques=0;
  for(;;){
    // escala truncada: quedarnos con ~M bits altos
    long s=(long)mpz_sizeinbase(one,2)-1-M; if(s<0)s=0;   // one = 2^B, asi que 2^(B-s) = 2^M
    mpz_tdiv_q_2exp(L,lo,s); mpz_tdiv_q_2exp(H,hi,s); mpz_add_ui(H,H,1);
    mpz_tdiv_q_2exp(os,one,s);                    // 2^(B-s)
    mpz_set_ui(A,1); mpz_set_ui(C,0); long k=0;
    while(mpz_sgn(L)>0 && k<M){
      long sh=(long)mpz_sizeinbase(L,2)-128; if(sh<0)sh=0;
      mpz_tdiv_q_2exp(num,os,sh);  // os es potencia de 2 => exacto
      mpz_tdiv_q_2exp(t,H,sh); mpz_add_ui(t,t,1); mpz_fdiv_q(q1,num,t);   // cota inferior de 1/x
      mpz_tdiv_q_2exp(t,L,sh); if(mpz_sgn(t)==0) break; mpz_fdiv_q(q2,num,t); // cota superior
      mpz_nextprime(P1,q1); mpz_nextprime(P2,q2);
      if(mpz_cmp(P1,P2)!=0) break;
      if(mpz_sizeinbase(P1,2)>62){fprintf(stderr,"termino enorme, paro\n"); break;}
      unsigned long long p=mpz_get_ui(P1), a=mpz_get_ui(q1)+1;
      for(unsigned long long c=a;c<p;c++) if(primo(c)){fprintf(stderr,"ERROR primo saltado %llu\n",c);return 3;}
      if(!primo(p)){fprintf(stderr,"ERROR %llu no primo\n",p);return 3;}
      blk[k++]=p;
      mpz_mul_ui(L,L,p); mpz_sub(L,L,os); mpz_mul_ui(H,H,p); mpz_sub(H,H,os);
      mpz_mul_ui(A,A,p); mpz_mul_ui(C,C,p); mpz_add_ui(C,C,1);
    }
    if(k==0) break;
    // aplicar x -> A x - C al intervalo completo
    mpz_mul_2exp(tmp,C,B);
    mpz_mul(lo,lo,A); mpz_sub(lo,lo,tmp);
    mpz_mul(hi,hi,A); mpz_sub(hi,hi,tmp);
    for(long i=0;i<k;i++){ n++; fprintf(ft,"%llu\n",blk[i]);
      if(mpz_cmp_ui(best,blk[i])<0){ mpz_set_ui(best,blk[i]); fprintf(fr,"%ld %llu\n",n,blk[i]); fflush(fr);
        printf("[%lds] record certificado en posicion %ld: %llu\n",(long)(time(NULL)-t0),n,blk[i]); fflush(stdout);} }
    bloques++;
    if(bloques%200==0){ fprintf(stderr,"[%lds] %ld terminos\n",(long)(time(NULL)-t0),n); fflush(ft);}
    if(mpz_sgn(lo)<=0) break;
  }
  printf("FIN: %ld terminos CERTIFICADOS en %lds\n",n,(long)(time(NULL)-t0));
  fclose(ft); fclose(fr); return 0;
}
