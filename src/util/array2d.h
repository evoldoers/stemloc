#ifndef ARRAY2D_INCLUDED
#define ARRAY2D_INCLUDED

#include <vector>
#include <functional>
#include <algorithm>
#include "util/logfile.h"

using namespace std;

// xy_container's must implement the following
//   operator==
//   swap (xy_container_type)
//   default, copy constructors
//  ...plus the following xy constructor...
//   xy_container_type (int xsize, int ysize, const_reference default_val)
//  ...and the following xy accessors...
//   inline const_reference get_xy_or_default (int x, int y, int xsize, int ysize) const    [nonperturbative]
//   inline reference get_xy (int x, int y, int xsize, int ysize)  [creates (x,y) entry if it does not exist]

template<class T>
struct array2d_dense_vector : vector<T>
{
  inline array2d_dense_vector() : vector<T>() { }
  inline array2d_dense_vector (const array2d_dense_vector<T>& a) : vector<T> (a) { }
  inline array2d_dense_vector (int xsize, int ysize, const T& default_val) : vector<T> (xsize*ysize, default_val) { }
  inline const T& get_xy_or_default (int x, int y, int xsize, int ysize) const { return (*this) [x + y * xsize]; }
  inline T& get_xy (int x, int y, int xsize, int ysize) { return (*this) [x + y * xsize]; }
};

// array2d class

/* Problems: confusingly, operator<< and operator>> output the transpose of the array, i.e. rows become columns
   This confusion arises from the (x,y) indexing convention of arrays and the (row,col) indexing of matrices.
   As a workaround, use write_rowcol() and read_rowcol() methods.
*/

template <class T, class xy_container_type = array2d_dense_vector<T> >
class array2d
{
public:
  typedef T          value_type;
  typedef T&         reference;
  typedef const T&   const_reference;
  
  typedef array2d <value_type, xy_container_type> array2d_type;

 private:
  int _xsize, _ysize;
  xy_container_type _data;
  
 public:
  
  int xsize() const { return _xsize; }
  int ysize() const { return _ysize; }

  // NB row/column addressing is opposite to matrices:
  // matrices use (row,column), we use (x,y)=(column,row)
  //

  reference operator()(int x, int y)
  {
    return _data.get_xy (x, y, _xsize, _ysize);
  }
  const_reference operator()(int x, int y) const
  {
    return _data.get_xy_or_default (x, y, _xsize, _ysize);
  }

  reference entry (int x, int y) { return (*this) (x, y); }

  void resize (int new_xsize, int new_ysize, const value_type& default_value)
    {
      array2d_type new_array (new_xsize, new_ysize, default_value);
      for (int x = 0; x < min (_xsize, new_xsize); ++x)
	for (int y = 0; y < min (_ysize, new_ysize); ++y)
	  new_array (x, y) = entry (x, y);
      swap (new_array);
    }

  void swap (array2d_type& a)
    {
      std::swap (_xsize, a._xsize);
      std::swap (_ysize, a._ysize);
      _data.swap (a._data);
    }

  // iterators
  struct xy_iterator : public iterator <forward_iterator_tag, T>
  {
    // data
    int x, y;
    array2d_type* a;
    // methods
    xy_iterator (int x, int y, array2d_type* a) : x(x), y(y), a(a) { }
    T& operator*() { return (*a)(x,y); }
    bool operator== (const xy_iterator& i) const { return y==i.y && x==i.x && a==i.a; }
    xy_iterator& operator++() { if (++x >= a->xsize()) { x = 0; ++y; } return *this; }
  };

  typedef xy_iterator iterator;
  typedef xy_iterator const_iterator;

  iterator begin() { return xy_iterator (0, 0, this); }
  iterator end() { return xy_iterator (0, ysize(), this); }
  const_iterator begin() const { return xy_iterator (0, 0, (array2d_type*) this); }
  const_iterator end() const { return xy_iterator (0, ysize(), (array2d_type*) this); }

  // row & column iterators
  class Row_iterator
  {
    // iterator typedefs (inheriting from iterator seems to crash the compiler)
  public:
    typedef T& reference;

    // the real stuff
  private:
    array2d_type* _array;
    int _row;
    int _col_offset;
  public:
    Row_iterator (array2d_type& a, int row, int col_offset = 0) : _array(&a), _row(row), _col_offset(col_offset) { }
    reference operator[] (int col) { return (*_array) (_row, col + _col_offset); }
    const_reference operator[] (int col) const { return (*_array) (_row, col + _col_offset); }
  };

  class Column_iterator
  {
    // iterator typedefs (inheriting from iterator seems to crash the compiler)
  public:
    typedef T& reference;

    // the real stuff
  private:
    array2d_type* _array;
    int _col;
    int _row_offset;
  public:
    Column_iterator (array2d_type& a, int col, int row_offset = 0) : _array(&a), _col(col), _row_offset(row_offset) { }
    reference operator[] (int row) { return (*_array) (row + _row_offset, _col); }
    const_reference operator[] (int row) const { return (*_array) (row + _row_offset, _col); }
  };

  // row & column views
  class Row_view
  {
  private:
    Row_iterator _begin;
    Row_iterator _end;
  public:

    Row_view (array2d_type& a, int row, int begin_col, int end_col)
      : _begin (a, row, begin_col), _end (a, row, end_col)
    { }

    // override operator[] to do range checking for debug compilation
    reference operator[] (int col)
    {
      return _begin[col];
    }
    const_reference operator[] (int col) const
    {
      return _begin[col];
    }
  };

  class Column_view
  {
  private:
    Column_iterator _begin;
    Column_iterator _end;
  public:

    Column_view (array2d_type& a, int col, int begin_row, int end_row)
      : _begin (a, col, begin_row), _end (a, col, end_row)
    { }

    // override operator[] to do range checking for debug compilation
    reference operator[] (int col)
    {
      return _begin[col];
    }
    const_reference operator[] (int col) const
    {
      return _begin[col];
    }
  };

  // constructors
  array2d() : _xsize(0), _ysize(0), _data() {}

  array2d (const array2d_type& a) :
    _xsize(a._xsize), _ysize(a._ysize), _data(a._data) {}
  
  array2d (int xsize, int ysize, const value_type& t) :
    _xsize(xsize), _ysize(ysize), _data(xsize, ysize, t)
    {}
  
  array2d (int xsize, int ysize) :
    _xsize(xsize), _ysize(ysize), _data(xsize, ysize, value_type())
    {}
};

template <class T, class xy_container_type>
ostream& operator<< (ostream& out, const array2d<T,xy_container_type>& a)
{
  for (int y = 0; y < a.ysize(); y++)
    for (int x = 0; x < a.xsize(); x++)
      out << ((array2d<T,xy_container_type>&) a) (x, y) << (x < a.xsize()-1 ? " " : "\n");
  return out;
}

#endif
