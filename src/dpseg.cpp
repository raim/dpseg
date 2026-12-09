#include <Rcpp.h>
using namespace Rcpp;


/// dpseg in Rcpp, see R/dpseg.R for documentation

// initialize a matrix to NA
// [[Rcpp::export]]
NumericMatrix na_matrix(int n){
  NumericMatrix m(n,n) ;
  std::fill( m.begin(), m.end(), NumericVector::get_na() ) ;
  return m ;
}


// [[Rcpp::export]]
NumericVector backtrace_c(NumericVector imax, int jumps=0) {

  int end = imax.size();
  NumericVector ends (end);
  ends[0] = end;
  int cnt = 1; 
  while ( end>1 ) {
    end = imax[end-1] - jumps;
    ends[cnt] = end;
    cnt += 1;
  }
  // cut and reverse
  NumericVector res (cnt);
  for ( int i=0; i<cnt; i++ ) 
    res[cnt-i-1] = ends[i];
  return res;

}


/// S_j = max_{j-maxl < i <= j-minl} S_[i-jumps] + fitscore(i,j) - P
/// NOTE: argument scoref is a dummy to be consistent with generic recursion
// [[Rcpp::export]]
List recursion_linreg_c(NumericVector x, NumericVector y, int maxl,
			bool jumps=0, double P=0, int minl=3, double S0=1.0,
			String type="var", bool storem=0, bool storev=1,
			String scoref="dummy") {

  int N = x.length();
  int maxn = maxl-minl+1; // length of considered S[i] vector
  
  // main results: S_j and positions i that yielded max
  NumericVector S(N);
  NumericVector imax(N);
  // vector "S_i + fitscore(i+1,j) - P" for max_{j-maxl < i <= j-minl}
  // si as Rcpp vector only to use Rcpp::which_max
  NumericVector si(maxn); // score function i+1 to j
  
  // incremental variance calculation vectors
  // NOTE: using NumericVector causes overflow problems for large numbers
  std::vector<long double> sx(N); 
  std::vector<long double> sy(N); 
  std::vector<long double> sx2(N); 
  std::vector<long double> sy2(N); 
  std::vector<long double> sxy(N);   

  // optionally stored values
  // TODO: save memory by declaring but only optionally allocating variables?
  //NumericVector ivar, islp, icpt, irsq, icor, vari, slpi, cpti, rsqi, cori;
  //if ( storev ) {
  // returned values
  NumericVector ivar(N); // variances i+1 to j for imax
  NumericVector islp(N); // slopes i+1 to j for imax
  NumericVector icpt(N); // intercepts i+1 to j for imax
  NumericVector irsq(N); // r-squared i+1 to j for imax
  NumericVector icor(N); // correlation i+1 to j for imax
  
  // internal 
  std::vector<double> vari(maxn); // variance i+1 to j
  std::vector<double> slpi(maxn); // slope i+1 to j
  std::vector<double> cpti(maxn); // intercept i+1 to j
  std::vector<double> rsqi(maxn); // r2 i+1 to j
  std::vector<double> cori(maxn); // correlation i+1 to j
  
  if ( storev ) {
    std::fill( ivar.begin(), ivar.end(), 0.0 );
    std::fill( islp.begin(), islp.end(), 0.0 );
    std::fill( icpt.begin(), icpt.end(), 0.0 );
    std::fill( irsq.begin(), irsq.end(), 0.0 );
    std::fill( icor.begin(), icor.end(), 0.0 );
  }
  
  // score function matrix: only required for educational movie
  NumericMatrix SCR(0,0);
  if ( storem )
    SCR = na_matrix(N); 
  
  // INITIALIZATION
  // initialize S and imax
  //S0 = 1;//-P;
  std::fill( S.begin(), S.end(), -P );
  std::fill( imax.begin(), imax.end(), 0.0 );

  // initialize x, y, x2, y2, xy
  std::fill( sx.begin(), sx.end(),0.0 );
  std::fill( sy.begin(), sy.end(),0.0 );
  std::fill( sx2.begin(), sx2.end(),0.0 );
  std::fill( sy2.begin(), sy2.end(),0.0 );
  std::fill( sxy.begin(), sxy.end(),0.0 );
  sx[0] = x[0];
  sy[0] = y[0];
  sx2[0] = x[0]*x[0];
  sy2[0] = y[0]*y[0];
  sxy[0] = y[0]*x[0];

  // variances
  long double Syy, Sxx, Sxy;
  // straight lines, count cases of Sxx=0 or Syy=0
  int cnt_sxx0 = 0;
  int cnt_syy0 = 0;
  
  // RECURSION
  for ( int j=1; j<N; j++ ) {

    // incremental calculation of variances
    sx[j]  =  sx[j-1] + x[j];        // \sum x
    sy[j]  =  sy[j-1] + y[j];        // \sum y
    sx2[j] = sx2[j-1] + x[j]*x[j];   // \sum x^2
    sy2[j] = sy2[j-1] + y[j]*y[j];   // \sum y^2
    sxy[j] = sxy[j-1] + x[j]*y[j];   // \sum x*y


    // variance from 1 to j - to get variance for first segment
    int n = j+1; // length n
    // Syy = \sum y^2 - (\sum y)^2/n
    Syy = sy2[j] - sy[j]*sy[j]/n;
    // Sxx = \sum x^2 - (\sum x)^2/n
    Sxx = sx2[j] - sx[j]*sx[j]/n;
    // Sxy = \sum x*y - \sum(x)*\sum(y)/n
    Sxy = sxy[j] - sx[j]*sy[j]/n;

    
    // calculate all scores i->j
    std::fill( si.begin(), si.end(),
	       - std::numeric_limits<double>::infinity() );
    
    int idx = std::max(maxl-(j+1),0); // start at i=1 at starts
    for ( ; idx < maxn; idx++ ) {

      // current index i = (j+1)-maxl+1+idx - 1-based index
      int i = (j+1)-maxl+idx; // 0-based array index i
      int ij = i-1 ; // sum of squares subtraction index
      n = j-ij; // length of segment i -> j

      long double scr, var, rsq, slp, cor;

      // sum values from i to j : subtract values from 1 to i-1
      if ( ij>=0 ) {
	// Syy = \sum y^2 - (\sum y)^2/n
	Syy = (sy2[j]-sy2[ij]) - (sy[j]-sy[ij])*(sy[j]-sy[ij])/n;
	// Sxx = \sum x^2 - (\sum x)^2/n
	Sxx = (sx2[j]-sx2[ij]) - (sx[j]-sx[ij])*(sx[j]-sx[ij])/n;
	// Sxy = \sum x*y - \sum(x)*\sum(y)/n
	Sxy = (sxy[j]-sxy[ij]) - (sx[j]-sx[ij])*(sy[j]-sy[ij])/n;
      }
      
      // slope 
      slp = Sxy/Sxx;
      // goodness of fit measures for scoring function
      var = (Syy - Sxy*slp) / (n-1);  // variance of residuals
      rsq = slp*Sxy/Syy;              // r-squared
      cor =  std::sqrt(rsq);          // Pearson correlation

      // TODO: catch and avoid numeric cancellation?
      // see https://de.wikipedia.org/wiki/Verschiebungssatz_(Statistik)

      // TODO: allow the following behaviour as option?
      // r2 and cor are 0 for horizontal lines, Sxy=Syy=0
      //if ( Syy==0.0 ) {
      //	rsq = 0.0; // rsq = 0/Sxx * 0/0 -> 0
      //	cor = 0.0; 
      //	if ( type == "r2" | type == "cor" )
      //	  warning("Syy==0: equal y-values or numeric cancellation in segment, using r2=0 and cor=0.");
      //}
      // var/r2/cor are undefined for vertical lines, Sxy=Sxx=0
      //if ( Sxx==0.0 ) {
      //	slp = std::numeric_limits<double>::infinity(); 
      //	rsq = 0.0;  // rsq = 0/0 * 0/Syy -> 0
      //	cor = 0.0;
      //	var = Syy/(n-1); // var = (Syy - 0*0/0)/(n-1)
      //	warning("Sxx==0: equal x-values or numeric cancellation in segment, using 0*0/0=0.");
      //}

      // score
      scr =  - std::numeric_limits<double>::infinity(); // compiler warning?
      if ( type=="var" )
	scr = -var;
      else if ( type=="sse" )
	scr = -(Syy - Sxy*slp); // residual sum of squares, = var*(n-1)
      else if ( type=="cor" )
	scr = cor -1;
      else if ( type=="r2" )
	scr = rsq -1;

      // horizontal lines, Sxy=Syy=0, r2/cor undefined
      // TODO: allow to set r2=cor=1 as option?
      if ( (Syy==0.0) && ((type=="r2") || (type=="cor")) ) {
	scr = - 1.0; // interpreting as r2=cor=0
	cnt_syy0++;
      }
      // vertical lines, Sxy=Sxx=0, all values undefined
      if ( Sxx==0.0 ) {
      	scr = - std::numeric_limits<double>::infinity();
	cnt_sxx0++;
      }

      // get S[i-jumps]
      double si1;
      if ( i-jumps == -1 )
	si1 =  S0;
      else
	si1 = S[i-jumps];

      // CALCULATE SCORE
      si[idx] = si1 + scr - P;


      // store values
      if ( storev ) {

	// slope & intercept i+1,j
	slpi[idx] = slp;
	if ( ij >= 0 )
	  cpti[idx] = ((sy[j]-sy[ij]) - slp*(sx[j]-sx[ij]))/n;
	else
	  cpti[idx] = ((sy[j]) - slp*(sx[j]))/n;

	// goodness of fit measures for scoring function
	vari[idx] = var;
	rsqi[idx] = rsq;
	cori[idx] = cor;
      }
      if ( storem )
	SCR(i,j) = scr;
    }

    // GET MAXIMUM SCORE
    // S[j] = max S[i-shift] + score(i,j)
    S[j] = max(si);
    idx = which_max(si);

    // ... store which i yielded maximum - 1-based index
    // i = (j+1)-maxl+idx // 0-based
    imax[j] = j-maxl+idx+1+1; // 1-based
    // ... store parameters i+1 to j
    if ( storev ) {
      ivar[j] = vari[idx];
      islp[j] = slpi[idx];
      icpt[j] = cpti[idx];
      irsq[j] = rsqi[idx];
      icor[j] = cori[idx];
    }
  }

  // WARNINGS
  if ( cnt_syy0>0 )
    warning("Syy==0: equal y-values or numeric cancellation in segment, score was set to -1 (r2=cor=0). This occurred %d times.", cnt_syy0);
  if ( cnt_sxx0>0 )
    warning("Sxx==0: equal x-values or numeric cancellation in segment, score was set to -infinity. This occurred %d times.", cnt_sxx0);


  // store recorded values
  List values;
  if ( storev )
    values = List::create(Named("ivar") =ivar, /* variance i+1 to j */
			  Named("islp") =islp, /* slope i+1 to j */
			  Named("icpt") =icpt, /* intercept i+1 to j*/
			  Named("irsq") =irsq, /* r2 i+1 to j */
			  Named("icor") =icor);/* cor i+1 to j */

  return List::create(Named("S") = S,    /* scoring vector S(j) */
		      Named("imax") = imax, /* back-tracing  */
		      Named("values") = values,
		      Named("SCR") = SCR);
}

/// SEGMENTATION INTO EXACTLY K SEGMENTS
/// S_k(j) = max_{j-maxl < i <= j-minl} S_{k-1}(i-jumps) + score(i,j),
/// with S_1(j) = score(1,j): the first segment starts at the first
/// data point, the last ends at the last. No penalty is used.

// score(i,j) from running sums; the same formulas and special cases
// as in recursion_linreg_c
class LinregScore {
public:
  int type; // 0: var, 1: sse, 2: cor, 3: r2, 4: wsse
  bool weighted;
  std::vector<long double> sx, sy, sx2, sy2, sxy, sw;
  // w: weights, used only for type "wsse"
  LinregScore(NumericVector x, NumericVector y, String stype,
	      NumericVector w = NumericVector(0)) {
    if ( stype=="var" ) type = 0;
    else if ( stype=="sse" ) type = 1;
    else if ( stype=="cor" ) type = 2;
    else if ( stype=="r2" ) type = 3;
    else if ( stype=="wsse" ) type = 4;
    else stop("unknown score type");
    weighted = (type==4);
    if ( weighted && w.length()!=x.length() )
      stop("weights must have the same length as x");
    int N = x.length();
    sx.resize(N); sy.resize(N); sx2.resize(N); sy2.resize(N); sxy.resize(N);
    sw.resize(N);
    for ( int j=0; j<N; j++ ) {
      // weighted sums, sum(w*x) etc.; unweighted: as in recursion_linreg_c
      long double wj = weighted ? (long double)w[j] : 1.0;
      long double ax = weighted ? wj*x[j] : (long double)x[j];
      long double ay = weighted ? wj*y[j] : (long double)y[j];
      long double ax2 = weighted ? wj*x[j]*x[j] : (long double)(x[j]*x[j]);
      long double ay2 = weighted ? wj*y[j]*y[j] : (long double)(y[j]*y[j]);
      long double axy = weighted ? wj*x[j]*y[j] : (long double)(x[j]*y[j]);
      if ( j==0 ) {
	sx[0] = ax; sy[0] = ay; sx2[0] = ax2; sy2[0] = ay2; sxy[0] = axy;
	sw[0] = wj;
      } else {
	sx[j]  =  sx[j-1] + ax;
	sy[j]  =  sy[j-1] + ay;
	sx2[j] = sx2[j-1] + ax2;
	sy2[j] = sy2[j-1] + ay2;
	sxy[j] = sxy[j-1] + axy;
	sw[j]  =  sw[j-1] + wj;
      }
    }
  }
  // sums of squares of segment i..j (0-based i <= j); returns n
  int sums(int i, int j, long double& Syy, long double& Sxx,
	   long double& Sxy, long double& Sx, long double& Sy,
	   long double& W) {
    int ij = i-1;
    int n = j-ij;
    if ( ij>=0 ) {
      Sx = sx[j]-sx[ij]; Sy = sy[j]-sy[ij];
      Syy = sy2[j]-sy2[ij]; Sxx = sx2[j]-sx2[ij]; Sxy = sxy[j]-sxy[ij];
      W = weighted ? sw[j]-sw[ij] : (long double) n;
    } else {
      Sx = sx[j]; Sy = sy[j];
      Syy = sy2[j]; Sxx = sx2[j]; Sxy = sxy[j];
      W = weighted ? sw[j] : (long double) n;
    }
    if ( weighted ) {
      Syy = Syy - Sy*Sy/W;
      Sxx = Sxx - Sx*Sx/W;
      Sxy = Sxy - Sx*Sy/W;
    } else {
      Syy = Syy - Sy*Sy/n;
      Sxx = Sxx - Sx*Sx/n;
      Sxy = Sxy - Sx*Sy/n;
    }
    return n;
  }
  double operator()(int i, int j) {
    long double Syy, Sxx, Sxy, Sx, Sy, W;
    int n = sums(i, j, Syy, Sxx, Sxy, Sx, Sy, W);
    if ( Sxx==0.0 )
      return - std::numeric_limits<double>::infinity();
    if ( Syy==0.0 && (type==2 || type==3) )
      return -1.0;
    long double slp = Sxy/Sxx;
    long double scr;
    if ( type==0 ) scr = -(Syy - Sxy*slp) / (n-1);
    else if ( type==1 || type==4 ) scr = -(Syy - Sxy*slp);
    else if ( type==2 ) scr = std::sqrt(slp*Sxy/Syy) - 1;
    else scr = slp*Sxy/Syy - 1;
    return scr;
  }
  // slope, intercept, (weighted) variance of residuals and r2
  void stats(int i, int j, double& slp, double& cpt, double& var,
	     double& rsq) {
    long double Syy, Sxx, Sxy, Sx, Sy, W;
    int n = sums(i, j, Syy, Sxx, Sxy, Sx, Sy, W);
    long double s = Sxy/Sxx;
    slp = s;
    cpt = (Sy - s*Sx)/W;
    var = (Syy - Sxy*s)/(n-1);
    rsq = s*Sxy/Syy;
  }
};

class MatrixScore {
public:
  NumericMatrix m;
  MatrixScore(NumericMatrix SCR) : m(SCR) {}
  double operator()(int i, int j) {
    double s = m(i,j);
    if ( ISNAN(s) ) return - std::numeric_limits<double>::infinity();
    return s;
  }
};

template <class F>
List recursionK(F& score, int N, int K, int maxl, int jumps, int minl) {

  const double ninf = - std::numeric_limits<double>::infinity();
  NumericMatrix S(K, N);
  IntegerMatrix imax(K, N);
  std::fill( S.begin(), S.end(), ninf );
  std::fill( imax.begin(), imax.end(), NA_INTEGER );

  // first segment: from 0 to j
  for ( int j=0; j<N; j++ ) {
    int n = j+1;
    if ( n>=minl && n<=maxl ) {
      S(0,j) = score(0,j);
      imax(0,j) = 0;
    }
  }
  // k-th segment from i to j, previous segment ends at i-jumps
  for ( int k=1; k<K; k++ ) {
    for ( int j=0; j<N; j++ ) {
      int ilo = std::max(j+1-maxl, 1); // i>0: first segment starts at 0
      int ihi = j+1-minl;
      double best = ninf;
      int ibest = NA_INTEGER;
      for ( int i=ilo; i<=ihi; i++ ) { // ascending: ties -> longest
	int p = i - jumps;
	if ( p<0 ) continue;
	double sp = S(k-1,p);
	if ( sp==ninf ) continue;
	double cand = sp + score(i,j);
	if ( cand > best ) {
	  best = cand;
	  ibest = i;
	}
      }
      S(k,j) = best;
      imax(k,j) = ibest;
    }
  }

  // BACKTRACE, 1-based ends as from backtrace_c: c(1, e_1, ..., e_K)
  double total = S(K-1,N-1);
  NumericVector ends(K+1);
  ends[0] = 1;
  if ( total!=ninf ) {
    int j = N-1;
    for ( int k=K-1; k>=0; k-- ) {
      ends[k+1] = j+1;
      int i = imax(k,j);
      j = i - jumps;
    }
  }
  return List::create(Named("S") = S(K-1,_),
		      Named("imax") = imax(K-1,_),
		      Named("score") = total,
		      Named("ends") = ends);
}

// [[Rcpp::export]]
List recursion_linreg_K_c(NumericVector x, NumericVector y, int K, int maxl,
			  int jumps=0, int minl=3, String type="var") {
  LinregScore score(x, y, type);
  return recursionK(score, x.length(), K, maxl, jumps, minl);
}

// [[Rcpp::export]]
List recursion_matrix_K(NumericMatrix y, int K, int maxl,
			int jumps=0, int minl=3) {
  MatrixScore score(y);
  return recursionK(score, y.nrow(), K, maxl, jumps, minl);
}

/// S_j = max_{j-maxl < i <= j-minl} S_[i-jumps] + scorematrix(i,j) - P
/// NOTE: arguments scoref is a dummy to be consistent with generic recursion
// [[Rcpp::export]]
List recursion_matrix(NumericVector x, NumericMatrix y, int maxl,
		      bool jumps=0, double P=0, int minl=3, double S0=1.0,
		      String type="matrix", bool storem=0, bool storev=1,
		      String scoref="dummy") {

  int N = y.nrow();
  int maxn = maxl-minl+1; // length of considered S[i] vector
  
  // main results: S_j and positions i that yielded max
  NumericVector S(N);
  NumericVector imax(N);
  // vector "S_i + fitscore(i+1,j) - P" for max_{j-maxl < i <= j-minl}
  // si as Rcpp vector only to use Rcpp::which_max
  NumericVector si(maxn); // score function i+1 to j
  
  
  // INITIALIZATION
  // initialize S and imax
  //S0 = 1;//-P;
  std::fill( S.begin(), S.end(), -P );
  std::fill( imax.begin(), imax.end(), 0.0 );


  // RECURSION
  for ( int j=1; j<N; j++ ) {

    // calculate all scores i->j
    std::fill( si.begin(), si.end(),
	       - std::numeric_limits<double>::infinity() );
    
    int idx = std::max(maxl-(j+1),0); // start at i=1 at starts
    for ( ; idx < maxn; idx++ ) {

      // current index i = (j+1)-maxl+1+idx - 1-based index
      int i = (j+1)-maxl+idx; // 0-based array index i
  

      // CALCULATE SCORE
      double si1;
      if ( i-jumps == -1 )
	si1 =  S0;
      else
	si1 = S[i-jumps]; 
      si[idx] = si1 + y(i,j) - P;
    }
    
    // GET MAXIMUM SCORE
    // S[j] = max S[i-shift] + score(i,j)
    S[j] = max(si);
    idx = which_max(si);

    // ... store which i yielded maximum - 1-based index
    // i = (j+1)-maxl+idx // 0-based
    imax[j] = j-maxl+idx+1+1; // 1-based
  }

  List values;
    
  return List::create(Named("S") = S,    /* scoring vector S(j) */
		      Named("imax") = imax); /* back-tracing  */
}

// # nocov start: legacy recursions scoref_c and scoref_oldc, not
// used by dpseg() since 0.1, kept for demonstration
/// S_j = max_{j-maxl < i <= j-minl} S_i + fitscore(i+1,j) - P
/// NOTE: outdated, kept for demonstration purposes; S0
/// jumps and S0 have no effect, just kept for consistency with wrapper
// [[Rcpp::export]]
List scoref_c(NumericVector x, NumericVector y, 
	      int minl, int maxl, double P, double S0,
	      const String type="var", bool jumps=1,
	      bool storem=0, bool storev=1) {
  
  int N = x.length();
  int maxn = maxl+1; // length of considered S[i] vector
  
  // main results: S_j and positions i that yielded max
  NumericVector S(N);
  NumericVector imax(N);
  // vector "S_i + fitscore(i+1,j) - P" for max_{j-maxl < i <= j-minl}
  // si as Rcpp vector only to use Rcpp::which_max
  NumericVector si(maxn); // score function i+1 to j
  
  // incremental variance calculation vectors
  // NOTE: using NumericVector causes overflow problems for large numbers
  std::vector<long double> sx(N); 
  std::vector<long double> sy(N); 
  std::vector<long double> sx2(N); 
  std::vector<long double> sy2(N); 
  std::vector<long double> sxy(N);   

  // optionally stored values

  // returned values
  NumericVector ivar(N); // variances i+1 to j for imax
  NumericVector jvar(N); // variance 1 to j (i=0)
  NumericVector islp(N); // slopes i+1 to j for imax
  NumericVector jslp(N); // slope 1 to j (i=0)
  NumericVector icpt(N); // intercepts i+1 to j for imax
  NumericVector jcpt(N); // intercepts 1 to j (i=0)
  NumericVector irsq(N); // r-squared i+1 to j for imax
  NumericVector jrsq(N); // r-squared 1 to j (i=0)
  NumericVector icor(N); // correlation i+1 to j for imax
  NumericVector jcor(N); // correlation 1 to j (i=0)
  
  // internal 
  std::vector<double> vari(maxn); // variance i+1 to j
  std::vector<double> slpi(maxn); // slope i+1 to j
  std::vector<double> cpti(maxn); // intercept i+1 to j
  std::vector<double> rsqi(maxn); // r2 i+1 to j
  std::vector<double> cori(maxn); // correlation i+1 to j
  
  std::fill( ivar.begin(), ivar.end(), 0.0 );
  std::fill( jvar.begin(), jvar.end(), 0.0 );
  std::fill( islp.begin(), islp.end(), 0.0 );
  std::fill( jslp.begin(), jslp.end(), 0.0 );
  std::fill( icpt.begin(), icpt.end(), 0.0 );
  std::fill( jcpt.begin(), jcpt.end(), 0.0 );
  std::fill( irsq.begin(), irsq.end(), 0.0 );
  std::fill( jrsq.begin(), jrsq.end(), 0.0 );
  std::fill( icor.begin(), icor.end(), 0.0 );
  std::fill( jcor.begin(), jcor.end(), 0.0 );
  
  jvar[0] = 0.0;
  jslp[0] = 0.0;
  jcpt[0] = 0.0;
  jrsq[0] = 0.0;
  jcor[0] = 0.0;
    
  
  // score function matrix: only required for educational movie
  NumericMatrix SCR(0,0);
  if ( storem )
    SCR = na_matrix(N); 
  
  // INITIALIZATION
  // initialize S and imax
  std::fill( S.begin(), S.end(), -P );
  std::fill( imax.begin(), imax.end(), 0.0 );

  // initialize x, y, x2, y2, xy
  std::fill( sx.begin(), sx.end(),0.0 );
  std::fill( sy.begin(), sy.end(),0.0 );
  std::fill( sx2.begin(), sx2.end(),0.0 );
  std::fill( sy2.begin(), sy2.end(),0.0 );
  std::fill( sxy.begin(), sxy.end(),0.0 );
  sx[0] = x[0];
  sy[0] = y[0];
  sx2[0] = x[0]*x[0];
  sy2[0] = y[0]*y[0];
  sxy[0] = y[0]*x[0];

  // variances
  long double Syy, Sxx, Sxy;
  // RECURSION
  for ( int j=1; j<N; j++ ) {

    // incremental calculation of variances
    sx[j]  =  sx[j-1] + x[j];        // \sum x
    sy[j]  =  sy[j-1] + y[j];        // \sum y
    sx2[j] = sx2[j-1] + x[j]*x[j];   // \sum x^2
    sy2[j] = sy2[j-1] + y[j]*y[j];   // \sum y^2
    sxy[j] = sxy[j-1] + x[j]*y[j];   // \sum x*y


    // variance from 1 to j - to get variance for first segment
    int n = j+1; // length n
    // Syy = \sum y^2 - (\sum y)^2/n
    Syy = sy2[j] - sy[j]*sy[j]/n;
    // Sxx = \sum x^2 - (\sum x)^2/n
    Sxx = sx2[j] - sx[j]*sx[j]/n;
    // Sxy = \sum x*y - \sum(x)*\sum(y)/n
    Sxy = sxy[j] - sx[j]*sy[j]/n;

    if ( storev ) {
      // slope 1 to j
      jslp[j] = Sxy/Sxx;
      // intercept 1 to j - TODO: why off?? correlates with slope!?
      jcpt[j] = sy[j]/n - jslp[j]*(sx[j])/n;
      // variance 1 to j
      jvar[j] = (Syy - Sxy*jslp[j]) / (n-1);
      // R2= b1^2 * Sxx/Syy
      jrsq[j] = jslp[j]*jslp[j]*Sxx/Syy;
      // correlation
      jcor[j] = std::pow(jrsq[j], 0.5);
    }
    
    // calculate all scores i->j
    std::fill( si.begin(), si.end(),
	       - std::numeric_limits<double>::infinity() );
    
    int idx = std::max(maxl-j,0);
    for ( ; idx < maxl; idx++ ) {
      
      int i = j-maxl+idx; // current index i
      n = j-i; // length of segment i+1 -> j
      double scr, var, rsq, slp, cor;
      
      //if ( n < minl ) continue;	

      // sum values from i+1 to j : subtract values from 1 to i
      // Syy = \sum y^2 - (\sum y)^2/n
      Syy = (sy2[j]-sy2[i]) - (sy[j]-sy[i])*(sy[j]-sy[i])/n;
      // Sxx = \sum x^2 - (\sum x)^2/n
      Sxx = (sx2[j]-sx2[i]) - (sx[j]-sx[i])*(sx[j]-sx[i])/n;
      // Sxy = \sum x*y - \sum(x)*\sum(y)/n
      Sxy = (sxy[j]-sxy[i]) - (sx[j]-sx[i])*(sy[j]-sy[i])/n;
      
      // slope 
      slp = Sxy/Sxx;

      // goodness of fit measures for scoring function
      var = (Syy - Sxy*slp) / (n-1);
      rsq = slp*slp*Sxx/Syy;
      if ( rsq>=0.0 )
	cor =  std::sqrt(rsq); //NOTE: abs(cor)
      else cor = 0;

      // score
      scr = - std::numeric_limits<double>::infinity(); // compiler warning
      if ( type=="var" ) 
	scr = -var;
      else if ( type=="cor" )
	scr = cor;
      else if ( type=="r2" )
	scr = rsq;
      
      // CALCULATE SCORE
      if ( j-i >= minl ) 
	if ( Sxx!=0.0 )  // avoid! see https://de.wikipedia.org/wiki/Verschiebungssatz_(Statistik)
	  si[idx] = S[i] + scr - P;

      // store values
      if ( storev ) {

	// slope & intercept i+1,j
	slpi[idx] = slp;
	cpti[idx] = ((sy[j]-sy[i]) - slp*(sx[j]-sx[i]))/n;

	// goodness of fit measures for scoring function
	vari[idx] = var;
	rsqi[idx] = rsq;
	cori[idx] =  cor;
      }
      if ( storem )
	SCR(i,j) = scr;
    }
    
    // GET MAXIMUM SCORE
    S[j] = max(si);
    idx = which_max(si);

    // ... store which i yielded maximum
    imax[j] = j-maxl + idx+1;
    // ... store parameters i+1 to j
    if ( storev ) {
      ivar[j] = vari[idx];
      islp[j] = slpi[idx];
      icpt[j] = cpti[idx];
      irsq[j] = rsqi[idx];
      icor[j] = cori[idx];
    }
  }

  // recorded values
  List values;
  if ( storev ) 
    values = List::create(Named("ivar") =ivar, /* variance i+1 to j */
			  Named("jvar") =jvar, /* variance 1 to j */
			  Named("islp") =islp, /* slope i+1 to j */
			  Named("jslp") =jslp, /* slope 1 to j */
			  Named("icpt") =icpt, /* intercept i+1 to j*/
			  Named("jcpt") =jcpt, /* intercept 1 to j */
			  Named("irsq") =irsq, /* r2 i+1 to j */
			  Named("jrsq") =jrsq, /* r2 1 to j */
			  Named("icor") =icor, /* cor i+1 to j */
			  Named("jcor") =jcor);/* cor 1 to j */
  
  return List::create(Named("S") = S,    /* scoring vector S(j) */
		      Named("imax") = imax, /* back-tracing  */
		      Named("values") = values,
		      Named("SCR") = SCR);  
}

/// S_j = max_{j-maxl < i <= j-minl} S_i + fitscore(i+1,j) - P
/// NOTE: this implementation has segments <minl at start (j<minl)
/// and is equivalent to the current R implementation;
/// jumps and S0 have no effect, just kept for consistency with wrapper
// [[Rcpp::export]]
List scoref_oldc(NumericVector x, NumericVector y, 
		 int minl, int maxl, double P, double S0,
		 const String type="var", bool jumps=0,
		 bool storem=0, bool storev=1) {

  int N = x.length();

  // main results: S_j and positions i that yielded max
  NumericVector S(N);
  NumericVector imax(N);
  NumericVector ieps(N); // variances i+1 to j for imax

  // score function matrix: only required for educational movie
  NumericMatrix SCR(0,0);
  if ( storem )
    SCR = na_matrix(N); 

  // vector "S_i + fitscore(i+1,j) - P" for max_{j-maxl < i <= j-minl}
  // si as Rcpp vector only to use Rcpp::which_max
  NumericVector si(maxl-minl+1); // score function i to j
  std::vector<double> epsi(maxl-minl+1); // variance i to j
  
  // incremental variance calculation vectors
  // NOTE: using NumericVector causes overflow problems for large numbers
  std::vector<long double> sx(N); 
  std::vector<long double> sy(N); 
  std::vector<long double> sx2(N); 
  std::vector<long double> sy2(N); 
  std::vector<long double> sxy(N); 

  // initialize S and imax
  std::fill( S.begin(), S.end(), -P );
  std::fill( imax.begin(), imax.end(), 0 );
  std::fill( ieps.begin(), ieps.end(), 0 );

  // initialize x, y, x2, y2, xy
  std::fill( sx.begin(), sx.end(),0 );
  std::fill( sy.begin(), sy.end(),0 );
  std::fill( sx2.begin(), sx2.end(),0 );
  std::fill( sy2.begin(), sy2.end(),0 );
  std::fill( sxy.begin(), sxy.end(),0 );
  sx[0] = x[0];
  sy[0] = y[0];
  sx2[0] = x[0]*x[0];
  sy2[0] = y[0]*y[0];
  sxy[0] = y[0]*x[0];

  for ( int j=1; j<N; j++ ) {

    // fill up variances
    sx[j]  =  sx[j-1] + x[j];        // \sum x
    sy[j]  =  sy[j-1] + y[j];        // \sum y
    sx2[j] = sx2[j-1] + x[j]*x[j];   // \sum x^2
    sy2[j] = sy2[j-1] + y[j]*y[j];   // \sum y^2
    sxy[j] = sxy[j-1] + x[j]*y[j];   // \sum x*y

    // calculate all scores i->j
    if ( j-minl >=  std::max(0, j-maxl) ) {
  
      std::fill( si.begin(), si.end(),
		 - std::numeric_limits<double>::infinity() );

      int idx = std::max(maxl-j,0);
      for ( ; idx <= (maxl-minl); idx++ ) {

	int i = j-maxl+idx; // current index i
	int n = j-i; // length of segment i -> j
	
	// variances
	long double Syy, Sxx, Sxy;

	// Syy = \sum y^2 - (\sum y)^2/n
	Syy = (sy2[j]-sy2[i]) - (sy[j]-sy[i])*(sy[j]-sy[i])/n;
	// Sxx = \sum x^2 - (\sum x)^2/n
	Sxx = (sx2[j]-sx2[i]) - (sx[j]-sx[i])*(sx[j]-sx[i])/n;
	// Sxy = \sum x*y - sum(x)*sum(y)/n
	Sxy = (sxy[j]-sxy[i]) - (sx[j]-sx[i])*(sy[j]-sy[i])/n;

	// SCORING FUNCTION: variance, from i to j:
	epsi[idx] = (Syy - (Sxy*Sxy)/Sxx) / (n-1);

	// store full matrix
	if ( storem )
	  SCR(i,j) = -epsi[idx];

	// CALCULATE SCORE
	if ( Sxx!=0.0 ) // TODO: why can Sxx be 0?
	  si[idx] = S[i] - epsi[idx] - P;
	
      }
      
      // get maximum 
      S[j] = max(si);
      idx = which_max(si);
      // ... and store which i yielded maximum
      imax[j] = j-maxl + idx+1;
      // ... and variances i+1 to j
      ieps[j] = epsi[idx];
      
    }
  }

  List values = List::create(Named("ivar") = ieps); /* variance i+1 to j */
		      //Named("sx") = sx, Named("sy")=sy, 
		      //Named("sx2") = sx2, Named("sy2")=sy2, 
		      //Named("sxy") = sxy, 
  
  return List::create(Named("S") = S,    /* scoring vector S(j) */
		      Named("imax") = imax, /* back-tracing  */
		      Named("values") = values, /* variance */
		      Named("SCR") = SCR);  
}

// # nocov end

/// S_j = max_{j-maxl < i <= j-minl} S_[i-jumps] + score(i,j) - P for a
/// score functor; the same initialization, indexing and tie-breaking as
/// recursion_linreg_c. Used for the weighted score "wsse".
List recursionP(LinregScore& score, int N, int maxl, int jumps, double P,
		int minl, double S0, bool storem, bool storev) {
  int maxn = maxl-minl+1;
  NumericVector S(N);
  NumericVector imax(N);
  NumericVector si(maxn);
  NumericVector ivar(N), islp(N), icpt(N), irsq(N), icor(N);
  NumericMatrix SCR(0,0);
  if ( storem )
    SCR = na_matrix(N);
  std::fill( S.begin(), S.end(), -P );
  std::fill( imax.begin(), imax.end(), 0.0 );
  int cnt_sxx0 = 0;
  for ( int j=1; j<N; j++ ) {
    std::fill( si.begin(), si.end(),
	       - std::numeric_limits<double>::infinity() );
    int idx = std::max(maxl-(j+1),0);
    for ( ; idx < maxn; idx++ ) {
      int i = (j+1)-maxl+idx;
      double scr = score(i, j);
      if ( scr == - std::numeric_limits<double>::infinity() )
	cnt_sxx0++;
      double si1;
      if ( i-jumps == -1 )
	si1 =  S0;
      else
	si1 = S[i-jumps];
      si[idx] = si1 + scr - P;
      if ( storem )
	SCR(i,j) = scr;
    }
    S[j] = max(si);
    idx = which_max(si);
    imax[j] = j-maxl+idx+1+1; // 1-based
    if ( storev ) {
      int i = (j+1)-maxl+idx;
      if ( i < 0 ) i = 0;
      double slp, cpt, var, rsq;
      score.stats(i, j, slp, cpt, var, rsq);
      ivar[j] = var; islp[j] = slp; icpt[j] = cpt; irsq[j] = rsq;
      icor[j] = std::sqrt(rsq);
    }
  }
  if ( cnt_sxx0>0 )
    warning("Sxx==0: equal x-values or numeric cancellation in segment, score was set to -infinity. This occurred %d times.", cnt_sxx0);
  List values;
  if ( storev )
    values = List::create(Named("ivar") =ivar, Named("islp") =islp,
			  Named("icpt") =icpt, Named("irsq") =irsq,
			  Named("icor") =icor);
  return List::create(Named("S") = S, Named("imax") = imax,
		      Named("values") = values, Named("SCR") = SCR);
}

/// weighted residual sum of squares, score -sum(w*r^2) of a weighted
/// linear regression, from weighted running sums
// [[Rcpp::export]]
List recursion_wsse_c(NumericVector x, NumericVector y, NumericVector w,
		      int maxl, bool jumps=0, double P=0, int minl=3,
		      double S0=1.0, bool storem=0, bool storev=1) {
  LinregScore score(x, y, "wsse", w);
  return recursionP(score, x.length(), maxl, jumps, P, minl, S0,
		    storem, storev);
}

// [[Rcpp::export]]
List recursion_wsse_K_c(NumericVector x, NumericVector y, NumericVector w,
			int K, int maxl, int jumps=0, int minl=3) {
  LinregScore score(x, y, "wsse", w);
  return recursionK(score, x.length(), K, maxl, jumps, minl);
}
