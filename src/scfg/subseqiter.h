#ifndef SUBSEQITER_INCLUDED
#define SUBSEQITER_INCLUDED

#include "scfg/foldenv.h"

struct Subseq_iterator
{
  // data
  const Fold_envelope& xenv;
  const Fold_envelope& yenv;
  const Pair_envelope& pair_env;
  const int xsubseqs;
  const int ysubseqs;
  int xsubseq_idx;
  int ysubseq_idx;
  // constructors
  inline Subseq_iterator (const Subseq_iterator& iter);
  // equality test operator
  inline int operator== (const Subseq_iterator& iter) const;
  inline int operator!= (const Subseq_iterator& iter) const;
};

// inline method defs

inline Subseq_iterator::Subseq_iterator (const Subseq_iterator& iter)
  : xenv(iter.xenv), yenv(iter.yenv), pair_env(iter.pair_env),
    xsubseqs(iter.xsubseqs), ysubseqs(iter.ysubseqs),
    xsubseq_idx(iter.xsubseq_idx), ysubseq_idx(iter.ysubseq_idx)
{ }

inline int Subseq_iterator::operator== (const Subseq_iterator& iter) const
{ return xsubseq_idx == iter.xsubseq_idx && ysubseq_idx == iter.ysubseq_idx; }

inline int Subseq_iterator::operator!= (const Subseq_iterator& iter) const
{ return xsubseq_idx != iter.xsubseq_idx || ysubseq_idx != iter.ysubseq_idx; }

#endif /* SUBSEQITER_INCLUDED */
