#ifndef PHONEBOOK_INCLUDED
#define PHONEBOOK_INCLUDED

#include <map>
#include "util/sstring.h"

// Phonebook class (map from sstring to int)

class Phonebook : public map<sstring,int>
{
public:

  Phonebook() : map<sstring,int>() { }

  // contains() method
  
  // lookup() method
  
  const int lookup (const sstring& k, const int default_value = -1) const
    { const_iterator i = find (k); return i == end() ? default_value : (*i).second; }
};

#endif
