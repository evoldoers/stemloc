#ifndef DOTPLOT_INCLUDED
#define DOTPLOT_INCLUDED

#include "util/array2d.h"
#include "seq/biosequence.h"
#include "util/score.h"

/// Base class for probability matrices.
/*
 * Both alignment and fold (for e.g. Pair SCFGs) dotplots inherit from this class.
 */
struct Dotplot : array2d<Prob> {

  /// axis labels
  Biosequence xseq;
  Biosequence yseq;

  /// constructor
  Dotplot() { }
  Dotplot (const Biosequence& x, const Biosequence& y);

  /// output methods
  /*
   * Output is formatted as:
   * .   x1   x2   x3
   * y1  .2   .2   .2
   * y2  .2   .2   .2
   */
  void write_dotplot (const sstring& filename) const;

  /// Fold dotplots go to PREFIX-SEQNAME, alignment dotplots to PREFIX-XSEQNAME-YSEQNAME.
  /// A '/' in a sequence name becomes '_' in the filename.
  void write_dotplot (const sstring& prefix, const sstring& seqname) const;
  void write_dotplot (const sstring& prefix, const sstring& xseqname, const sstring& yseqname) const;

  /// seqname with each '/' replaced by '_'
  static sstring filename_part (const sstring& seqname);

};

#endif /*DOTPLOT_INCLUDED*/	
