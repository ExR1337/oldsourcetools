// Stand-in for Valve's vis.h, cmdlib.h and mathlib for the vvis flow benchmark: the same
// types and the same inline math as Valve's headers, so flow.cpp compiles unchanged.
#pragma once
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdarg.h>
#include <vector>
#include <mutex>
#if defined( _MSC_VER )
#include <intrin.h>
#endif
#include <emmintrin.h>

typedef float vec_t;
typedef unsigned char byte;
typedef int qboolean;
#ifdef _WIN32
#define stricmp _stricmp
#else
#include <strings.h>
#define stricmp strcasecmp
#endif

class Vector
{
public:
	vec_t x, y, z;
	Vector() {}
	Vector( vec_t X, vec_t Y, vec_t Z ) : x( X ), y( Y ), z( Z ) {}
	vec_t &operator[]( int i ) { return ( (vec_t *)this )[i]; }
	vec_t operator[]( int i ) const { return ( (const vec_t *)this )[i]; }
	Vector operator+( const Vector &v ) const { return Vector( x + v.x, y + v.y, z + v.z ); }
	Vector operator*( float f ) const { return Vector( x * f, y * f, z * f ); }
};

extern const Vector vec3_origin;

inline vec_t DotProduct( const Vector &a, const Vector &b ) { return ( a.x*b.x + a.y*b.y + a.z*b.z ); }
inline void VectorSubtract( const Vector &a, const Vector &b, Vector &c ) { c.x = a.x - b.x; c.y = a.y - b.y; c.z = a.z - b.z; }
inline void VectorAdd( const Vector &a, const Vector &b, Vector &c ) { c.x = a.x + b.x; c.y = a.y + b.y; c.z = a.z + b.z; }
inline void VectorCopy( const Vector &a, Vector &b ) { b.x = a.x; b.y = a.y; b.z = a.z; }
inline void VectorScale( const Vector &in, vec_t scale, Vector &out ) { out.x = in.x * scale; out.y = in.y * scale; out.z = in.z * scale; }
inline void ClearBounds( Vector &mins, Vector &maxs ) { mins.x = mins.y = mins.z = 99999; maxs.x = maxs.y = maxs.z = -99999; }
inline void AddPointToBounds( const Vector &v, Vector &mins, Vector &maxs )
{
	for ( int i = 0; i < 3; i++ )
	{
		vec_t val = v[i];
		if ( val < mins[i] ) mins[i] = val;
		if ( val > maxs[i] ) maxs[i] = val;
	}
}

#define ON_VIS_EPSILON  0.01
#define SIDE_FRONT		0
#define SIDE_BACK		1
#define SIDE_ON			2
#define MAX_MAP_PORTALS	65536
#define MAX_MAP_LEAFS	65536

template< class T > class CUtlVector
{
public:
	int Count() const { return (int)m_v.size(); }
	int AddToTail( const T &t ) { m_v.push_back( t ); return (int)m_v.size() - 1; }
	T &operator[]( int i ) { return m_v[i]; }
	const T &operator[]( int i ) const { return m_v[i]; }
	std::vector< T > m_v;
};

class CThreadFastMutex
{
public:
	std::mutex m;
};
#define AUTO_LOCK_FM( mtx ) std::lock_guard< std::mutex > _autolock( ( mtx ).m )
void ThreadSleep( unsigned ms );

void Error( const char *fmt, ... );
void Msg( const char *fmt, ... );
void Warning( const char *fmt, ... );
void qprintf( const char *fmt, ... );

#define	MAX_PORTALS	65536

#define	PORTALFILE	"PRT1"

extern bool g_bUseRadius;
extern double g_VisRadius;

struct plane_t
{
	Vector		normal;
	float		dist;
};

#define MAX_POINTS_ON_WINDING	64
#define	MAX_POINTS_ON_FIXED_WINDING	12

struct winding_t
{
	qboolean	original;
	int		numpoints;
	Vector	points[MAX_POINTS_ON_FIXED_WINDING];
};

typedef enum {stat_none, stat_working, stat_done} vstatus_t;
struct portal_t
{
	plane_t		plane;
	int			leaf;
	Vector		origin;
	float		radius;
	winding_t	*winding;
	vstatus_t	status;
	byte		*portalfront;
	byte		*portalflood;
	byte		*portalvis;
	int			nummightsee;
};

struct leaf_t
{
	CUtlVector<portal_t *> portals;
};

struct pstack_t
{
	byte		mightsee[MAX_PORTALS/8];
	pstack_t	*next;
	leaf_t		*leaf;
	portal_t	*portal;
	winding_t	*source;
	winding_t	*pass;
	winding_t	windings[3];
	int			freewindings[3];
	plane_t		portalplane;
};

struct threaddata_t
{
	portal_t	*base;
	int			c_chains;
	pstack_t	pstack_head;
};

extern	int			g_numportals;
extern	int			portalclusters;
extern	portal_t	*portals;
extern	leaf_t		*leafs;
extern	int		leafbytes, leaflongs;
extern	int		portalbytes, portallongs;
extern	portal_t	*sorted_portals[MAX_MAP_PORTALS*2];
extern bool g_bVMPIEarlyExit;

#define CheckBit( bitstring, bitNumber )	( (bitstring)[ ((bitNumber) >> 3) ] & ( 1 << ( (bitNumber) & 7 ) ) )
#define SetBit( bitstring, bitNumber )	( (bitstring)[ ((bitNumber) >> 3) ] |= ( 1 << ( (bitNumber) & 7 ) ) )
#define ClearBit( bitstring, bitNumber )	( (bitstring)[ ((bitNumber) >> 3) ] &= ~( 1 << ( (bitNumber) & 7 ) ) )
