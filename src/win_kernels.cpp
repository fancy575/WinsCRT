#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <limits>


using namespace Rcpp;

static inline double INF() {
  return std::numeric_limits<double>::infinity();
}

static inline int infer_nsubj(const IntegerVector& subj, int nsubj_in) {
  if (nsubj_in > 0) return nsubj_in;
  int m = 0;
  for (R_xlen_t i=0; i<subj.size(); ++i) m = std::max(m, subj[i]);
  if (m <= 0) stop("Cannot infer nsubj: subj must be positive integers.");
  return m;
}

static inline int infer_K(const IntegerVector& status, int K_in) {
  if (K_in > 0) return K_in;
  int K = 0;
  for (R_xlen_t i=0; i<status.size(); ++i) K = std::max(K, status[i]);
  if (K <= 0) stop("Cannot infer K: no positive status found; fatal level must exist as max(status).");
  return K;
}

static inline int infer_C(const IntegerVector& cluster) {
  int C = 0;
  for (R_xlen_t i=0; i<cluster.size(); ++i) {
    if (cluster[i] <= 0) stop("cluster must be positive integers.");
    C = std::max(C, cluster[i]);
  }
  if (C <= 0) stop("cluster labels must be positive integers.");
  return C;
}

// Build per-subject arrays:
//  - subj_cluster[si] in 1..C
//  - Cterm[si] = terminal time: min(censor_time, fatal_time) but they cannot both exist;
//               INF if no terminal record
//  - T[si,k] earliest time of event type k (k=1..K), INF if none;
//            fatal is k=K; censor is not stored in T; it only truncates comparability.
// Enforced if strict=TRUE:
//  - subject cannot have both censor(0) and fatal(K)
//  - at most one censor(0), at most one fatal(K)
//  - no record (any status) after terminal time
//  - subject must appear in exactly one cluster
static void build_subject_arrays(
  const IntegerVector& subj,
  const IntegerVector& cluster,
  const NumericVector& time,
  const IntegerVector& status,
  int nsubj,
  int K,
  bool strict,
  IntegerVector& subj_cluster,
  std::vector<double>& Cterm,
  std::vector<double>& T
) {
  const int nobs = subj.size();
  subj_cluster = IntegerVector(nsubj);

  std::vector<int> seen_cluster(nsubj, 0);
  std::vector<int> has_cens(nsubj, 0), has_fatal(nsubj, 0);
  std::vector<double> t_cens(nsubj, INF()), t_fatal(nsubj, INF());

  // event times by type 1..K
  T.assign((size_t)nsubj * (size_t)K, INF());

  // 1) scan rows; assign clusters; store earliest event time per type; store censor/fatal time
  for (int r=0; r<nobs; ++r) {
    int s = subj[r];
    int c = cluster[r];
    double tt = time[r];
    int st = status[r];

    if (s <= 0 || s > nsubj) stop("subj must be in 1..nsubj.");
    if (!R_finite(tt) || tt < 0) stop("time must be finite and >= 0.");
    if (st < 0 || st > K) stop("status must be in 0..K, where K is fatal=max(status).");

    int si = s - 1;

    if (!seen_cluster[si]) {
      subj_cluster[si] = c;
      seen_cluster[si] = 1;
    } else if (subj_cluster[si] != c) {
      stop("A subject appears in multiple clusters (invalid).");
    }

    if (st == 0) {
      if (has_cens[si]) stop("A subject has multiple censor (0) records (invalid).");
      has_cens[si] = 1;
      t_cens[si] = tt;
    } else if (st == K) {
      if (has_fatal[si]) stop("A subject has multiple fatal (K) records (invalid).");
      has_fatal[si] = 1;
      t_fatal[si] = tt;
      // also store as event type K
      size_t idx = (size_t)si * (size_t)K + (size_t)(K-1);
      T[idx] = std::min(T[idx], tt);
    } else if (st > 0) {
      // non-fatal event type st
      size_t idx = (size_t)si * (size_t)K + (size_t)(st-1);
      T[idx] = std::min(T[idx], tt);
    }
  }

  // 2) terminal time and strict checks
  Cterm.assign(nsubj, INF());
  for (int si=0; si<nsubj; ++si) {
    if (!seen_cluster[si]) stop("Some subj indices in 1..nsubj have no records (invalid).");
    if (has_cens[si] && has_fatal[si]) stop("A subject has both censor(0) and fatal(K) records (invalid).");
    if (has_fatal[si]) Cterm[si] = t_fatal[si]; // observation ends at death
    else if (has_cens[si]) Cterm[si] = t_cens[si];
    else Cterm[si] = INF(); // no terminal record (allowed)
  }

  if (strict) {
    for (int r=0; r<nobs; ++r) {
      int si = subj[r] - 1;
      double tt = time[r];
      double ct = Cterm[si];
      if (R_finite(ct) && tt > ct) {
        stop("Found a record after the subject's terminal time (strict=TRUE).");
      }
    }
  }
}

// Pairwise hierarchical comparison under your censoring rule.
// Returns +1 if a wins (better), -1 if a loses, 0 tie.
// Inputs:
//  - Cterm[si] terminal/censor time (INF if no terminal)
//  - T[si,k] earliest time of event type k (k=1..K), INF if none
// Severity order: K (fatal) down to 1 (least severe).
static inline int cmp_subjects(
  int a, int b,
  const std::vector<double>& Cterm,
  const std::vector<double>& T,
  int K
) {
  double Ca = Cterm[a];
  double Cb = Cterm[b];

  for (int k = K; k >= 1; --k) {
    double ta = T[(size_t)a * (size_t)K + (size_t)(k-1)];
    double tb = T[(size_t)b * (size_t)K + (size_t)(k-1)];
    bool da = R_finite(ta);
    bool db = R_finite(tb);

    if (da && db) {
      if (ta > tb) return +1; // later severe event => better
      if (ta < tb) return -1;
      // equal -> cannot decide at this level, move down
      continue;
    }

    if (da && !db) {
      // a has event at ta; b has no event k observed
      // decide only if b is observed through ta
      if (Cb >= ta) return -1; // b is event-free through ta, so a is worse
      // otherwise not comparable at this level
      continue;
    }

    if (!da && db) {
      if (Ca >= tb) return +1; // a event-free through tb, so a is better
      continue;
    }

    // neither has event k observed -> tie at this level
    continue;
  }

  return 0;
}

// [[Rcpp::export]]
Rcpp::List win_core_fast_cpp(
  Rcpp::IntegerVector subj,
  Rcpp::IntegerVector cluster,
  Rcpp::NumericVector time,
  Rcpp::IntegerVector status,
  int nsubj = 0,
  int K = 0,
  bool strict = true
) {
  if (subj.size() != cluster.size() || subj.size() != time.size() || subj.size() != status.size())
    stop("subj, cluster, time, status must have the same length.");

  nsubj = infer_nsubj(subj, nsubj);
  K = infer_K(status, K);
  int C = infer_C(cluster);

  IntegerVector subj_cluster;
  std::vector<double> Cterm;
  std::vector<double> T;
  build_subject_arrays(subj, cluster, time, status, nsubj, K, strict, subj_cluster, Cterm, T);

  // subject counts per cluster
  IntegerVector N_clust(C);
  for (int si=0; si<nsubj; ++si) {
    int c = subj_cluster[si];
    if (c <= 0 || c > C) stop("Internal error: subj_cluster out of range.");
    N_clust[c-1] += 1;
  }

  NumericVector S(C);          // cluster net scores
  NumericMatrix Tmat(C, C);    // tie counts between clusters (symmetric)
  NumericMatrix Umat(C, C);    // signed win-loss totals between clusters (antisymmetric)

  // O(nsubj^2 * K): exact pairwise comparison under cmp_subjects rule
  for (int i=0; i<nsubj; ++i) {
    int ci = subj_cluster[i] - 1;
    for (int j=i+1; j<nsubj; ++j) {
      int cj = subj_cluster[j] - 1;
      int out = cmp_subjects(i, j, Cterm, T, K);

      if (out == 0) {
        if (ci != cj) {
          Tmat(ci, cj) += 1.0;
          Tmat(cj, ci) += 1.0;
        }
      } else {
        // cluster scores (within-cluster pairs cancel automatically)
        S[ci] += (double)out;
        S[cj] -= (double)out;

        // cluster-pair signed totals for leave-one-out / JEL
        if (ci != cj) {
          Umat(ci, cj) += (double)out;    // +1 means cluster ci subject beat cluster cj subject
          Umat(cj, ci) -= (double)out;
        }
      }
    }
  }

  return List::create(
    _["S"] = S,
    _["N_clust"] = N_clust,
    _["Tmat"] = Tmat,
    _["Umat"] = Umat,
    _["subj_cluster"] = subj_cluster,
    _["K"] = K
  );
}


// [[Rcpp::export]]
Rcpp::List win_core_tc_fast_cpp(
  Rcpp::IntegerVector subj,
  Rcpp::IntegerVector cluster,
  Rcpp::IntegerVector trt,
  Rcpp::NumericVector time,
  Rcpp::IntegerVector status,
  int nsubj = 0,
  int K = 0,
  bool strict = true
) {
  if (subj.size() != cluster.size() || subj.size() != time.size() || subj.size() != status.size() || subj.size() != trt.size())
    stop("subj, cluster, trt, time, status must have the same length.");

  nsubj = infer_nsubj(subj, nsubj);
  K = infer_K(status, K);
  int C = infer_C(cluster);

  IntegerVector subj_cluster;
  std::vector<double> Cterm;
  std::vector<double> T;
  build_subject_arrays(subj, cluster, time, status, nsubj, K, strict, subj_cluster, Cterm, T);

  // subject-level treatment (constant within subject)
  IntegerVector subj_trt(nsubj);
  std::vector<int> seen_trt(nsubj, 0);
  for (R_xlen_t r=0; r<trt.size(); ++r) {
    int si = subj[r] - 1;
    int a = trt[r];
    if (a != 0 && a != 1) stop("trt must be coded 0/1.");
    if (!seen_trt[si]) {
      subj_trt[si] = a;
      seen_trt[si] = 1;
    } else if (subj_trt[si] != a) {
      stop("Treatment varies within subject (invalid).");
    }
  }
  for (int si=0; si<nsubj; ++si) if (!seen_trt[si]) stop("Some subjects missing treatment label (invalid).");

  // cluster-level treatment (constant within cluster)
  IntegerVector A_clust(C);
  std::vector<int> seenA(C, 0);

  IntegerVector N_clust(C);
  for (int si=0; si<nsubj; ++si) {
    int c = subj_cluster[si] - 1;
    int a = subj_trt[si];
    N_clust[c] += 1;
    if (!seenA[c]) {
      A_clust[c] = a;
      seenA[c] = 1;
    } else if (A_clust[c] != a) {
      stop("Treatment not constant within cluster (invalid CRT).");
    }
  }

  // index sets
  std::vector<int> idxT, idxC_;
  idxT.reserve(nsubj);
  idxC_.reserve(nsubj);
  for (int si=0; si<nsubj; ++si) {
    if (subj_trt[si] == 1) idxT.push_back(si);
    else idxC_.push_back(si);
  }
  int n1 = (int)idxT.size();
  int n0 = (int)idxC_.size();
  if (n1 == 0 || n0 == 0) stop("Need at least one treated and one control subject.");

  NumericVector t_win(nsubj), t_loss(nsubj);
  NumericVector c_twin(nsubj), c_tloss(nsubj);
  double W = 0.0, L = 0.0, Ttie = 0.0;

  // Exact O(n1*n0*K) pairwise comparison under your rule
  for (int ii=0; ii<n1; ++ii) {
    int i = idxT[ii];
    for (int jj=0; jj<n0; ++jj) {
      int j = idxC_[jj];
      int out = cmp_subjects(i, j, Cterm, T, K); // +1 treated wins, -1 treated loses, 0 tie
      if (out == 0) {
        Ttie += 1.0;
      } else if (out > 0) {
        W += 1.0;
        t_win[i] += 1.0;
        c_twin[j] += 1.0;   // treated wins against this control
      } else {
        L += 1.0;
        t_loss[i] += 1.0;
        c_tloss[j] += 1.0;  // treated loses against this control
      }
    }
  }

  return List::create(
    _["t_win"] = t_win,
    _["t_loss"] = t_loss,
    _["c_twin"] = c_twin,
    _["c_tloss"] = c_tloss,
    _["W"] = W,
    _["L"] = L,
    _["T"] = Ttie,
    _["n1"] = n1,
    _["n0"] = n0,
    _["subj_cluster"] = subj_cluster,
    _["subj_trt"] = subj_trt,
    _["N_clust"] = N_clust,
    _["A_clust"] = A_clust,
    _["K"] = K
  );
}
