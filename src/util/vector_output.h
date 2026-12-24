#ifndef VECTOR_OUTPUT_INCLUDED
#define VECTOR_OUTPUT_INCLUDED

#include <iostream>
#include <vector>

using namespace std;

template <class T>
ostream& operator<< (ostream&o, const vector<T>&v)
{
  for (int i = 0; i < (int) v.size(); i++) { o << v[i]; if (i < (int) v.size()-1) o << " "; }
  return o;
}

#endif
