#ifndef SINGLE_FAST_DP_INCLUDED
#define SINGLE_FAST_DP_INCLUDED

#include "hmm/singledp.h"

// Single HMM DP classes
// the following implementation works with Digitized_biosequence's and supports Metascores.
//
struct Single_fast_emit_calculator : Metascore_calculator
{
  const Named_profile&         np;
  const Digitized_biosequence& dsq;
  const Alphabet*              alphabet;   // optional, for display purposes only

  static const char* calc_type() { return "digitised"; }

  inline Score calc_emit_score (int state, int seqpos) const
    {
      Score sc = hmm.emit[state][dsq[seqpos]];
      add_meta (sc, state, seqpos);
      return sc;
    }

  char char_at_pos (int x) const
  {
    int i = dsq[x];
    if (alphabet) return alphabet->int2char (i);
    if (i < 10) return i + '0';
    return i-10 + 'a';
  }

};

// factory for the above DP classes
// converts Digitized_biosequence's into Score_profile's before passing them to DP routines
// hence this class is somewhat slow, and this is reflected in the name

class Single_fast_matrix_factory : public Single_matrix_factory
{
public:
  Single_fast_matrix_factory() { }

  static Single_fast_matrix_factory instance;  // singleton
};

#endif
