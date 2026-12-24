#include <algorithm>
#include "hmm/singlehmm.h"
#include "hmm/singledp.h"
#include "util/rnd.h"

Score Transition_methods::path_transition_score (const Transition_scores& ts, const vector<int>& state_path)
{
  Score sc = 0;
  for (int i = 1; i < (int) state_path.size(); ++i) ScorePMulAcc (sc, ts.transition (state_path[i-1], state_path[i]));
  return sc;
}
