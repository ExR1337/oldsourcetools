// vvis flow benchmark: loads a .prt, runs Valve's vvis portal flow (flow_orig.cpp) and the
// faster one (flow_new.cpp) on the same portals, compares every portal's visibility bit for
// bit, and times both.
//
// usage: visbench file.prt [threads] [orig|new|both]
//
// flow_orig.cpp is Valve's vvis flow.cpp, flow_new.cpp the changed one
// (compilers32/changes/src/utils/vvis/flow.cpp), both unchanged: vis.h here stands in for
// Valve's headers with the same types and inline math.
#include "vis.h"
#include <thread>
#include <atomic>
#include <chrono>

const Vector vec3_origin( 0, 0, 0 );
bool g_bUseRadius = false;
double g_VisRadius = 4096.0f * 4096.0f;
int g_numportals, portalclusters;
portal_t *portals;
leaf_t *leafs;
int leafbytes, leaflongs, portalbytes, portallongs;
portal_t *sorted_portals[MAX_MAP_PORTALS*2];
bool g_bVMPIEarlyExit = false;
static bool s_verbose = false;

void Error( const char *fmt, ... ) { va_list a; va_start( a, fmt ); vfprintf( stderr, fmt, a ); va_end( a ); fprintf( stderr, "\n" ); exit( 1 ); }
void Msg( const char *fmt, ... ) { va_list a; va_start( a, fmt ); vprintf( fmt, a ); va_end( a ); }
void Warning( const char *fmt, ... ) { va_list a; va_start( a, fmt ); vprintf( fmt, a ); va_end( a ); }
void qprintf( const char *fmt, ... ) { if ( !s_verbose ) return; va_list a; va_start( a, fmt ); vprintf( fmt, a ); va_end( a ); }

namespace orig
{
bool g_bVMPIEarlyExit = false;
#include "flow_orig.cpp"
}
namespace fast
{
bool g_bVMPIEarlyExit = false;
#ifndef FLOWFILE
#define FLOWFILE "flow_new.cpp"
#endif
#include FLOWFILE
}

// ---- from Valve's vvis.cpp
winding_t *NewWinding( int points )
{
	if ( points > MAX_POINTS_ON_WINDING )
		Error( "NewWinding: %i points", points );
	size_t size = (size_t)( &( (winding_t *)0 )->points[points] );
	if ( size < sizeof( winding_t ) )
		size = sizeof( winding_t );
	winding_t *w = (winding_t *)malloc( size );
	memset( w, 0, size );
	return w;
}

static void CrossProduct( const Vector &a, const Vector &b, Vector &c )
{
	c.x = a.y*b.z - a.z*b.y;
	c.y = a.z*b.x - a.x*b.z;
	c.z = a.x*b.y - a.y*b.x;
}

static vec_t VectorNormalize( Vector &v )
{
	vec_t l = sqrtf( v.x*v.x + v.y*v.y + v.z*v.z );
	vec_t den = 1.f / ( l + 1.192092896e-07F );
	v.x *= den; v.y *= den; v.z *= den;
	return l;
}

static void PlaneFromWinding( winding_t *w, plane_t *plane )
{
	Vector v1, v2;
	VectorSubtract( w->points[2], w->points[1], v1 );
	VectorSubtract( w->points[0], w->points[1], v2 );
	CrossProduct( v2, v1, plane->normal );
	VectorNormalize( plane->normal );
	plane->dist = DotProduct( w->points[0], plane->normal );
}

static void SetPortalSphere( portal_t *p )
{
	Vector total( 0, 0, 0 ), dist;
	winding_t *w = p->winding;
	for ( int i = 0; i < w->numpoints; i++ )
		VectorAdd( total, w->points[i], total );
	for ( int i = 0; i < 3; i++ )
		total[i] /= w->numpoints;
	float bestr = 0;
	for ( int i = 0; i < w->numpoints; i++ )
	{
		VectorSubtract( w->points[i], total, dist );
		float r = sqrtf( dist.x*dist.x + dist.y*dist.y + dist.z*dist.z );
		if ( r > bestr )
			bestr = r;
	}
	VectorCopy( total, p->origin );
	p->radius = bestr;
}

static void LoadPortals( const char *name )
{
	FILE *f = fopen( name, "r" );
	if ( !f )
		Error( "couldn't read %s", name );
	char magic[80];
	if ( fscanf( f, "%79s\n%i\n%i\n", magic, &portalclusters, &g_numportals ) != 3 )
		Error( "failed to read header" );
	if ( stricmp( magic, PORTALFILE ) )
		Error( "not a portal file" );
	if ( g_numportals * 2 >= MAX_PORTALS )
		Error( "too many portals" );

	leafbytes = ( ( portalclusters + 63 ) & ~63 ) >> 3;
	leaflongs = leafbytes / sizeof( long );
	portalbytes = ( ( g_numportals * 2 + 63 ) & ~63 ) >> 3;
	portallongs = portalbytes / sizeof( long );

	portals = (portal_t *)malloc( 2 * g_numportals * sizeof( portal_t ) );
	memset( portals, 0, 2 * g_numportals * sizeof( portal_t ) );
	leafs = new leaf_t[portalclusters];

	portal_t *p = portals;
	for ( int i = 0; i < g_numportals; i++ )
	{
		int numpoints, leafnums[2];
		if ( fscanf( f, "%i %i %i ", &numpoints, &leafnums[0], &leafnums[1] ) != 3 )
			Error( "reading portal %i", i );
		if ( numpoints > MAX_POINTS_ON_WINDING )
			Error( "portal %i has too many points", i );
		if ( (unsigned)leafnums[0] > (unsigned)portalclusters || (unsigned)leafnums[1] > (unsigned)portalclusters )
			Error( "reading portal %i", i );
		winding_t *w = p->winding = NewWinding( numpoints );
		w->original = true;
		w->numpoints = numpoints;
		for ( int j = 0; j < numpoints; j++ )
		{
			double v[3];
			if ( fscanf( f, "(%lf %lf %lf ) ", &v[0], &v[1], &v[2] ) != 3 )
				Error( "reading portal %i", i );
			for ( int k = 0; k < 3; k++ )
				w->points[j][k] = v[k];
		}
		if ( fscanf( f, "\n" ) ) {}
		plane_t plane;
		PlaneFromWinding( w, &plane );

		leafs[leafnums[0]].portals.AddToTail( p );
		p->winding = w;
		VectorSubtract( vec3_origin, plane.normal, p->plane.normal );
		p->plane.dist = -plane.dist;
		p->leaf = leafnums[1];
		SetPortalSphere( p );
		p++;

		leafs[leafnums[1]].portals.AddToTail( p );
		p->winding = NewWinding( w->numpoints );
		p->winding->numpoints = w->numpoints;
		for ( int j = 0; j < w->numpoints; j++ )
			VectorCopy( w->points[w->numpoints - 1 - j], p->winding->points[j] );
		p->plane = plane;
		p->leaf = leafnums[0];
		SetPortalSphere( p );
		p++;
	}
	fclose( f );
}

static int PComp( const void *a, const void *b )
{
	if ( ( *(portal_t **)a )->nummightsee == ( *(portal_t **)b )->nummightsee )
		return 0;
	if ( ( *(portal_t **)a )->nummightsee < ( *(portal_t **)b )->nummightsee )
		return -1;
	return 1;
}

// Valve's RunThreadsOnIndividual: work items handed out in order
typedef void ( *WorkFn )( int, int );
static void RunThreads( int count, int numThreads, WorkFn fn )
{
	std::atomic< int > next( 0 );
	std::vector< std::thread > threads;
	for ( int t = 0; t < numThreads; t++ )
	{
		threads.push_back( std::thread( [&, t]() {
			for ( ;; )
			{
				int i = next++;
				if ( i >= count )
					break;
				fn( t, i );
			}
		} ) );
	}
	for ( auto &th : threads )
		th.join();
}

static double Now() { return std::chrono::duration< double >( std::chrono::steady_clock::now().time_since_epoch() ).count(); }

// cluster vis as vvis builds it (ClusterMerge), before the cross check
static void ClusterVis( std::vector< byte > &out )
{
	out.assign( (size_t)portalclusters * leafbytes, 0 );
	std::vector< byte > portalvector( portalbytes );
	for ( int c = 0; c < portalclusters; c++ )
	{
		memset( portalvector.data(), 0, portalbytes );
		leaf_t *leaf = &leafs[c];
		for ( int i = 0; i < leaf->portals.Count(); i++ )
		{
			portal_t *p = leaf->portals[i];
			for ( int j = 0; j < portalbytes; j++ )
				portalvector[j] |= p->portalvis[j];
			SetBit( portalvector.data(), (int)( p - portals ) );
		}
		byte *dst = &out[(size_t)c * leafbytes];
		for ( int i = 0; i < g_numportals * 2; i++ )
			if ( CheckBit( portalvector.data(), i ) )
				SetBit( dst, portals[i].leaf );
		SetBit( dst, c );
	}
}

int main( int argc, char **argv )
{
	if ( argc < 2 )
		Error( "usage: visbench file.prt [threads] [orig|new|both]" );
	int numThreads = argc > 2 ? atoi( argv[2] ) : 1;
	const char *which = argc > 3 ? argv[3] : "both";
	LoadPortals( argv[1] );
	printf( "%s: %d clusters, %d portals, %d threads\n", argv[1], portalclusters, g_numportals, numThreads );

	double t0 = Now();
	RunThreads( g_numportals * 2, numThreads, orig::BasePortalVis );
	printf( "BasePortalVis %.2fs\n", Now() - t0 );
	for ( int i = 0; i < g_numportals * 2; i++ )
		sorted_portals[i] = &portals[i];
	qsort( sorted_portals, g_numportals * 2, sizeof( sorted_portals[0] ), PComp );

	std::vector< std::vector< byte > > visOrig, visNew;
	std::vector< byte > clOrig, clNew;
	double tOrig = 0, tNew = 0;
	bool runOrig = strcmp( which, "new" ) != 0, runNew = strcmp( which, "orig" ) != 0;

	if ( runOrig )
	{
		for ( int i = 0; i < g_numportals * 2; i++ ) { memset( portals[i].portalvis, 0, portalbytes ); portals[i].status = stat_none; }
		t0 = Now();
		RunThreads( g_numportals * 2, numThreads, orig::PortalFlow );
		tOrig = Now() - t0;
		printf( "Valve's PortalFlow  %.2fs\n", tOrig );
		for ( int i = 0; i < g_numportals * 2; i++ )
			visOrig.push_back( std::vector< byte >( portals[i].portalvis, portals[i].portalvis + portalbytes ) );
		ClusterVis( clOrig );
	}
	if ( runNew )
	{
		for ( int i = 0; i < g_numportals * 2; i++ ) { memset( portals[i].portalvis, 0, portalbytes ); portals[i].status = stat_none; }
		t0 = Now();
		RunThreads( g_numportals * 2, numThreads, fast::PortalFlow );
		tNew = Now() - t0;
		printf( "faster PortalFlow   %.2fs\n", tNew );
		for ( int i = 0; i < g_numportals * 2; i++ )
			visNew.push_back( std::vector< byte >( portals[i].portalvis, portals[i].portalvis + portalbytes ) );
		ClusterVis( clNew );
	}

	// a checksum of the cluster vis, to compare runs
	const std::vector< byte > &cl = runNew ? clNew : clOrig;
	unsigned long long h = 1469598103934665603ULL;
	long long total = 0;
	for ( size_t i = 0; i < cl.size(); i++ )
	{
		h = ( h ^ cl[i] ) * 1099511628211ULL;
		for ( int b = 0; b < 8; b++ )
			total += ( cl[i] >> b ) & 1;
	}
	printf( "cluster vis checksum %016llx, %lld visible pairs\n", h, total );

	if ( runOrig && runNew )
	{
		int diffPortals = 0;
		for ( int i = 0; i < g_numportals * 2; i++ )
			if ( visOrig[i] != visNew[i] )
				diffPortals++;
		bool same = ( clOrig == clNew ) && !diffPortals;
		printf( "RESULT: %s (%d portals differ), %.2fx faster\n", same ? "IDENTICAL" : "DIFFERENT", diffPortals, tNew > 0 ? tOrig / tNew : 0.0 );
		return same ? 0 : 2;
	}
	return 0;
}
