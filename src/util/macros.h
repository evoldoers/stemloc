// miscellaneous useful macros

#ifndef MACROS_INCLUDED
#define MACROS_INCLUDED

#include <ctype.h>
#include <iostream>

// Import standard namespace.
using namespace std;

// DART version (can be overridden on the compiler command line)
#ifndef PACKAGE_VERSION
#define PACKAGE_VERSION "0.2"
#endif
#define DART_VERSION_STRING PACKAGE_VERSION

// TRUE and FALSE
#define TRUE 1
#define FALSE 0

// Container iterator macros. There are two kinds:
// (1) template iterator macros, using "typename";
// (2) nontemplate iterator macros, using typedefs without "typename".

// Prefixes used by the iterator macros
#define DART_END_ITER  _end_

// (1) template iterator macros, using "typename"
#define template_for_contents(ContainerType, Container, Iterator) for ( typename ContainerType ::iterator Iterator = ( Container ).begin(), DART_END_ITER ## Iterator = ( Container ).end(); !(Iterator == DART_END_ITER ## Iterator); ++ Iterator )

#define template_for_const_contents(ContainerType, Container, Iterator) for ( typename ContainerType ::const_iterator Iterator = ( Container ).begin(), DART_END_ITER ## Iterator = ( Container ).end(); !(Iterator == DART_END_ITER ## Iterator); ++ Iterator )

// (2) nontemplate iterator macros, using typedefs without "typename"
#define for_contents(ContainerType, Container, Iterator) for ( ContainerType ::iterator Iterator = ( Container ).begin(), DART_END_ITER ## Iterator = ( Container ).end(); !(Iterator == DART_END_ITER ## Iterator); ++ Iterator )

#define for_const_contents(ContainerType, Container, Iterator) for ( ContainerType ::const_iterator Iterator = ( Container ).begin(), DART_END_ITER ## Iterator = ( Container ).end(); !(Iterator == DART_END_ITER ## Iterator); ++ Iterator )

#define for_const_reverse_contents(ContainerType, Container, Iterator) for ( ContainerType ::const_reverse_iterator Iterator = ( Container ).rbegin(), DART_END_ITER ## Iterator = ( Container ).rend(); !(Iterator == DART_END_ITER ## Iterator); ++ Iterator )

// for_iterator macro
#define for_iterator(IteratorType, Iterator, Begin, End) for ( IteratorType Iterator = Begin, DART_END_ITER ## Iterator = End; !(Iterator == DART_END_ITER ## Iterator); ++ Iterator )

// Directory separator
#define DIR_SEP_CHAR '/'

#define DART_DEBUG_MODE_STRING "release"

#endif
