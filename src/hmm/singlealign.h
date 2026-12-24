#ifndef SINGLE_ALIGN_INCLUDED
#define SINGLE_ALIGN_INCLUDED

#include "hmm/singledp.h"

class Single_HMM_alignment : public Named_rows
{
public:
  Single_HMM_scores&           hmm;
  vector<const Named_profile*> prof;
  vector<vector<int> >         state_path;
  Single_HMM_counts            total_counts;
  int                          aligned_rows;

protected:
  vector<Score>                null_emit_sc;    // null model; -infinity by default
  Score                        null_prior_sc;   // prior score for null model; -infinity by default
  Score                        model_prior_sc;  // prior score for Single_HMM  (= prob2score(1-score2prob(null_prior_sc)))
  vector<Score>                prof_null_sc;    // null scores for each sequence

public:

  bool                  operator== (const Single_HMM_alignment& a) const { return state_path == a.state_path; }
  Single_HMM_alignment& operator= (const Single_HMM_alignment& a) { row_name = a.row_name; prof = a.prof; state_path = a.state_path; total_counts = a.total_counts; return *this; }
};

#endif
