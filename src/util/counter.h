// multi-digit counter class and iterator adaptors
// counter is little-endian, ie LSD-first.

#ifndef COUNTER_INCLUDED
#define COUNTER_INCLUDED

#include <iostream>
#include <vector>
#include <iterator>
#include "util/dexception.h"
#include "util/logfile.h"

// class for iterating through a tuple of bounded integers, e.g. co-ordinates in a multidimensional array
class Counter : public vector<int>
{

private:
  vector<int> _begin;
  vector<int> _end;
  vector<int> _multiplier;
  
 public:
  void reset() { *this = _begin; }

  Counter& swap (Counter& c) { _begin.swap(c._begin); _end.swap(c._end); _multiplier.swap(c._multiplier); vector<int>::swap (c); return *this; }

  Counter& operator+=(ptrdiff_t d)
    {
      for (int i = 0; i < (int) size(); i++)
	{
	  int diff = _end[i] - _begin[i];
	  if (((*this)[i] += d % diff) >= _end[i])
	    {
	      (*this)[i] -= diff;
	      d += diff;
	    }
	  d /= diff;
	}
      return *this;
    }

  Counter& operator-=(ptrdiff_t d)
    {
      for (int i = 0; i < (int) size(); i++)
	{
	  int diff = _end[i] - _begin[i];
	  if (((*this)[i] -= d % diff) < _begin[i])
	    {
	      (*this)[i] += diff;
	      d += diff;
	    }
	  d /= diff;
	}
      return *this;
    }

  Counter operator+(ptrdiff_t d) const { Counter result (*this); result += d; return result; }
  Counter operator-(ptrdiff_t d) const { Counter result (*this); result -= d; return result; }
  
  ptrdiff_t operator-(const vector<int>& c) const
    {
      ptrdiff_t d = 0;
      for (int i = 0; i < (int) size(); i++)
	d += ((*this)[i] - c[i]) * _multiplier[i];
      return d;
    }

  Counter& operator=(const vector<int>& v)
    {
      if (v.size() != size()) THROW Standard_exception ("Counter dimensionality mismatch");
      ((vector<int>&)*this) = v;
      return *this;
    }

  const vector<int>& begin() const { return _begin; }
  const vector<int>& end() const { return _end; }

  Counter() {}

  Counter(const vector<int>& init, const vector<int>& begin, const vector<int>& end) :
    vector<int> (init), _begin(begin), _end(end)
    {
      int mul = 1;
      for (int i = 0; i < (int) size(); i++) { _multiplier.push_back(mul); mul *= _end[i] - _begin[i]; }
    }

};

#endif
