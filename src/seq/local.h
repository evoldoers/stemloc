#ifndef LOCAL_INCLUDED
#define LOCAL_INCLUDED

#include "seq/alignment.h"

struct Local_alignment : Alignment
{
  vector<int> start_coord;

  Local_alignment (int rows = 0) : Alignment (rows), start_coord (rows, (int) 0) { }

  void reset (int rows = 0) { Alignment::reset(rows); start_coord = vector<int> (rows, (int) 0); }
  void clear() { reset(0); }
};

#endif
