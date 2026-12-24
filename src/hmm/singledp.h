#ifndef SINGLE_DP_INCLUDED
#define SINGLE_DP_INCLUDED

#include "hmm/singledptmpl.h"

// Metascore calculator
struct Metascore_calculator
{
  const Single_HMM_scores& hmm;
  const vector<Metascore>& meta_sc;

  inline void add_meta (Score& sc, int state, int seqpos) const
  {
    for_const_contents (vector<int>, hmm.metascore_idx[state], metascore_idx)
      ScorePMulAcc (sc, meta_sc[*metascore_idx][seqpos]);
  }
  
};

// Single HMM DP classes
// the following implementation works with ungapped profiles (Score_profile's) and so may be slow.
//
struct Single_emit_calculator : Metascore_calculator
{
  const Meta_profile&      mp;
  const Score_profile&     seq;
  const Alphabet*          alphabet;   // optional, for display purposes only

  static const char* calc_type() { return "profile"; }

  inline Score calc_emit_without_meta (int state, const Symbol_score_map& ssmap) const
  {
    const vector<Score>& emit = hmm.emit[state];
    
    Score sc = -InfinityScore;
    for_const_contents (Symbol_score_map, ssmap, ss)
      ScorePSumAcc (sc, ScorePMul (emit[(*ss).first], (*ss).second));

    return sc;
  }

  inline Score calc_emit_score (int state, int seqpos) const
    {
      Score sc = calc_emit_without_meta (state, seq[seqpos]);
      add_meta (sc, state, seqpos);
      return sc;
    }

  char char_at_pos (int x) const
    {
      const Symbol_score_map& m = seq[x];
      if (alphabet) return alphabet->score2char (m);
      int i = Score_profile::score_map_consensus(m);
      if (i < 10) return i + '0';
      return i-10 + 'a';
    }
  
};

// factory for the above DP classes
// converts Digitized_biosequence's into Score_profile's before passing them to DP routines
// hence this class is somewhat slow, and this is reflected in the name

#endif
