// Verificacion RIGUROSA de la expansion de Coste de pi-3 (OEIS A079366) con aritmetica de intervalos exacta.
// pi-3 esta en [lo/2^B, hi/2^B]: cotas garantizadas por MPFR con redondeo hacia abajo y hacia arriba.
// El mapa x -> P*x - 1 es creciente, asi que el intervalo se propaga de forma exacta con enteros.
// Un termino solo se acepta si es el MISMO para todo el intervalo; en cuanto no lo es, se para.
// Uso: ./certificar BITS terminos.txt
#include <stdio.h>
#include <stdlib.h>
#include <gmp.h>
#include <mpfr.h>
// Primalidad determinista por division de prueba (los primos aqui son < 2^40), para no fiarse solo de tests probabilisticos.
static int primo(unsigned long long n){ if(n<2)return 0; for(unsigned long long d=2;d*d<=n;d++) if(n%d==0) return 0; return 1; }
int main(int argc,char**argv){
  if(argc<3){fprintf(stderr,"uso: %s BITS terminos.txt\n",argv[0]);return 1;}
  long B=atol(argv[1]); FILE*f=fopen(argv[2],"r"); if(!f){perror(argv[2]);return 1;}
  mpfr_t p; mpfr_init2(p,B+64);
  mpz_t one,lo,hi,t,num,q1,q2,P1,P2,ref; mpz_inits(one,lo,hi,t,num,q1,q2,P1,P2,ref,NULL);
  mpz_set_ui(one,1); mpz_mul_2exp(one,one,B);
  mpfr_const_pi(p,MPFR_RNDD); mpfr_sub_ui(p,p,3,MPFR_RNDD); mpfr_mul_2si(p,p,B,MPFR_RNDD); mpfr_get_z(lo,p,MPFR_RNDD);
  mpfr_const_pi(p,MPFR_RNDU); mpfr_sub_ui(p,p,3,MPFR_RNDU); mpfr_mul_2si(p,p,B,MPFR_RNDU); mpfr_get_z(hi,p,MPFR_RNDU);
  mpfr_clear(p);
  long n=0; char buf[256]; mpz_t best; mpz_init(best);
  while(mpz_sgn(lo)>0){
    long s=(long)mpz_sizeinbase(lo,2)-128; if(s<0)s=0;
    mpz_set_ui(num,1); mpz_mul_2exp(num,num,B-s);
    mpz_tdiv_q_2exp(t,hi,s); mpz_add_ui(t,t,1); mpz_fdiv_q(q1,num,t);   // cota inferior de 1/x
    mpz_tdiv_q_2exp(t,lo,s); if(mpz_sgn(t)==0) break; mpz_fdiv_q(q2,num,t); // cota superior de 1/x
    mpz_nextprime(P1,q1); mpz_nextprime(P2,q2);
    if(mpz_cmp(P1,P2)!=0) break;
    { if(mpz_sizeinbase(P1,2)>40){printf("primo demasiado grande para division de prueba\n");break;}
      unsigned long long a=mpz_get_ui(q1)+1, b=mpz_get_ui(P1);
      for(unsigned long long c=a;c<b;c++) if(primo(c)){printf("ERROR: %llu es primo y nextprime lo salto\n",c);return 3;}
      if(!primo(b)){printf("ERROR: %llu no es primo\n",b);return 3;} }
    if(!fgets(buf,sizeof buf,f)) break;
    mpz_set_str(ref,buf,10);
    if(mpz_cmp(ref,P1)!=0){ gmp_printf("DISCREPANCIA en termino %ld: archivo %Zd, certificado %Zd\n",n+1,ref,P1); return 2; }
    n++;
    if(mpz_cmp(P1,best)>0){ mpz_set(best,P1); gmp_printf("record certificado: posicion %ld valor %Zd\n",n,P1); fflush(stdout);}
    mpz_mul(lo,lo,P1); mpz_sub(lo,lo,one);
    mpz_mul(hi,hi,P1); mpz_sub(hi,hi,one);
  }
  printf("CERTIFICADOS: los primeros %ld terminos del archivo son correctos (demostrado con intervalos).\n",n);
  return 0;
}
