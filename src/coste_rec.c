// Expansion de Coste en primos de pi-3 (OEIS A079366) y sus records (A079368).
// Uso: ./coste_rec BITS nombre
//   Escribe nombre_terminos.txt (un primo por linea) y nombre_records.txt (posicion valor).
// Se para solo cuando la precision ya no garantiza los terminos (margen de 128 bits).
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <gmp.h>
#include <mpfr.h>
int main(int argc,char**argv){
  if(argc<3){fprintf(stderr,"uso: %s BITS nombre\n",argv[0]);return 1;}
  long prec=atol(argv[1]); char fn[512];
  sprintf(fn,"%s_terminos.txt",argv[2]); FILE*ft=fopen(fn,"w");
  sprintf(fn,"%s_records.txt",argv[2]);  FILE*fr=fopen(fn,"w");
  mpfr_t x,lo,inv,fra; mpfr_init2(x,prec); mpfr_init2(lo,256); mpfr_init2(inv,256); mpfr_init2(fra,256);
  mpfr_const_pi(x,MPFR_RNDN); mpfr_sub_ui(x,x,3,MPFR_RNDN);
  mpz_t q,P,best; mpz_inits(q,P,best,NULL);
  double gastado=0; long i=0; time_t t0=time(NULL);
  for(;;){
    mpfr_set(lo,x,MPFR_RNDN); mpfr_ui_div(inv,1,lo,MPFR_RNDN); mpfr_get_z(q,inv,MPFR_RNDD);
    mpfr_frac(fra,inv,MPFR_RNDN); double f=mpfr_get_d(fra,MPFR_RNDN);
    if(f<1e-30||f>1-1e-30){ mpfr_t big; mpfr_init2(big,prec); mpfr_ui_div(big,1,x,MPFR_RNDN); mpfr_get_z(q,big,MPFR_RNDD); mpfr_clear(big);}
    mpz_nextprime(P,q);
    gastado += mpz_sizeinbase(P,2);
    if(gastado > prec-128) break;
    i++;
    gmp_fprintf(ft,"%Zd\n",P);
    if(mpz_cmp(P,best)>0){ mpz_set(best,P);
      gmp_fprintf(fr,"%ld %Zd\n",i,P); fflush(fr);
      gmp_printf("[%lds] record en posicion %ld: %Zd\n",(long)(time(NULL)-t0),i,P); fflush(stdout);}
    mpfr_mul_z(x,x,P,MPFR_RNDN); mpfr_sub_ui(x,x,1,MPFR_RNDN);
    if(mpfr_sgn(x)<=0){fprintf(stderr,"ERROR x<=0 en %ld\n",i);break;}
  }
  printf("FIN: %ld terminos fiables en %lds\n",i,(long)(time(NULL)-t0));
  fclose(ft); fclose(fr); return 0;
}
