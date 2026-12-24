#ifndef GFF_INCLUDED
#define GFF_INCLUDED

#include <deque>
#include "util/sstring.h"
#include "util/Regexp.h"
#include "seq/biosequence.h"

// special characters for group field
#define GFF_group_field_split_char    ';'
#define GFF_group_field_assign_char   '='
#define GFF_group_field_multival_char ','

// special keys for group field (GFF3)
#define GFF_ID_tag     "ID"
#define GFF_Parent_tag "Parent"

// enumerated values for strand and frame fields
struct GFF_enum
{
  // enumerations
  enum Strand { PlusStrand = 1, MinusStrand = -1, NoStrand = 0 };
  enum Frame { FrameZero = 0, FrameOne = 1, FrameTwo = 2, NoFrame = -1 };
};

// GFF feature
struct GFF : GFF_enum, NSE
{
  // GFF regexp
  static Regexp regexp;

  // fields
  sstring source;
  sstring feature;  // aka "type"
  double  score;
  Strand  strand;
  Frame   frame;
  sstring group;

  // constructor
  GFF() : NSE(), score(0.), strand(NoStrand), frame(NoFrame) { }

  // helpers
  inline int length() const { return end + 1 - start; }
  static Strand string2strand (const sstring& strand_str);
  static Frame string2frame (const sstring& frame_str);

  // method to parse a line of a GFF file
  void initialise (const sstring& s);

  // methods to munge key=value pairs in and out of the group field
  static Regexp key_value_regexp;

  // specific methods for masking
  static const char* mask_tens_key;
  static const char* mask_units_key;
  static const char* seq_key;

  // I/O
  friend istream& operator>> (istream& ins, GFF& gff);
};

struct GFF_list : deque<GFF>, GFF_enum
{
  // basic IO
  friend istream& operator>> (istream& in, GFF_list& gff_list);

  // file IO
  void load (const char* filename);
};

#endif
