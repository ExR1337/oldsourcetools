//========= Copyright Valve Corporation, All rights reserved. ============//
//
// Purpose: 
//
// $NoKeywords: $
//
//=============================================================================//
#include "vis.h"
#include "vmpi.h"
#include <immintrin.h>
#if defined( _MSC_VER )
#include <intrin.h>
#define FLOW_NOINLINE __declspec( noinline )
#define FLOW_INLINE __forceinline
#define FLOW_AVX2
#define FLOW_ALIGN32 __declspec( align( 32 ) )
#else
#include <cpuid.h>
#define FLOW_NOINLINE __attribute__( ( noinline ) )
#define FLOW_INLINE inline __attribute__( ( always_inline ) )
#define FLOW_AVX2 __attribute__( ( target( "avx2" ) ) )
#define FLOW_ALIGN32 __attribute__( ( aligned( 32 ) ) )
#endif

int g_TraceClusterStart = -1;
int g_TraceClusterStop = -1;
/*

  each portal will have a list of all possible to see from first portal

  if (!thread->portalmightsee[portalnum])

  portal mightsee

  for p2 = all other portals in leaf
	get sperating planes
	for all portals that might be seen by p2
		mark as unseen if not present in seperating plane
	flood fill a new mightsee
	save as passagemightsee


  void CalcMightSee (leaf_t *leaf, 
*/

int CountBits (byte *bits, int numbits)
{
	int		i;
	int		c;

	c = 0;
	for (i=0 ; i<numbits ; i++)
		if ( CheckBit( bits, i ) )
			c++;

	return c;
}

int		c_fullskip;
int		c_portalskip, c_leafskip;
int		c_vistest, c_mighttest;

int		c_chop, c_nochop;

int		active;

extern bool g_bVMPIEarlyExit;


void CheckStack (leaf_t *leaf, threaddata_t *thread)
{
	pstack_t	*p, *p2;

	for (p=thread->pstack_head.next ; p ; p=p->next)
	{
//		Msg ("=");
		if (p->leaf == leaf)
			Error ("CheckStack: leaf recursion");
		for (p2=thread->pstack_head.next ; p2 != p ; p2=p2->next)
			if (p2->leaf == p->leaf)
				Error ("CheckStack: late leaf recursion");
	}
//	Msg ("\n");
}


winding_t *AllocStackWinding (pstack_t *stack)
{
	int		i;

	for (i=0 ; i<3 ; i++)
	{
		if (stack->freewindings[i])
		{
			stack->freewindings[i] = 0;
			return &stack->windings[i];
		}
	}

	Error ("Out of memory. AllocStackWinding: failed");

	return NULL;
}

void FreeStackWinding (winding_t *w, pstack_t *stack)
{
	int		i;

	i = w - stack->windings;

	if (i<0 || i>2)
		return;		// not from local

	if (stack->freewindings[i])
		Error ("FreeStackWinding: allready free");
	stack->freewindings[i] = 1;
}

/*
==============
ChopWinding

==============
*/

#ifdef _WIN32
#pragma warning (disable:4701)
#endif

winding_t	*ChopWinding (winding_t *in, pstack_t *stack, plane_t *split)
{
	vec_t	dists[128];
	int		sides[128];
	int		counts[3];
	vec_t	dot;
	int		i, j;
	Vector	mid;
	winding_t	*neww;

	counts[0] = counts[1] = counts[2] = 0;

// determine sides for each point
	for (i=0 ; i<in->numpoints ; i++)
	{
		dot = DotProduct (in->points[i], split->normal);
		dot -= split->dist;
		dists[i] = dot;
		if (dot > ON_VIS_EPSILON)
			sides[i] = SIDE_FRONT;
		else if (dot < -ON_VIS_EPSILON)
			sides[i] = SIDE_BACK;
		else
		{
			sides[i] = SIDE_ON;
		}
		counts[sides[i]]++;
	}

	if (!counts[1])
		return in;		// completely on front side
	
	if (!counts[0])
	{
		FreeStackWinding (in, stack);
		return NULL;
	}

	sides[i] = sides[0];
	dists[i] = dists[0];
	
	neww = AllocStackWinding (stack);

	neww->numpoints = 0;

	for (i=0 ; i<in->numpoints ; i++)
	{
		Vector& p1 = in->points[i];

		if (neww->numpoints == MAX_POINTS_ON_FIXED_WINDING)
		{
			FreeStackWinding (neww, stack);
			return in;		// can't chop -- fall back to original
		}

		if (sides[i] == SIDE_ON)
		{
			VectorCopy (p1, neww->points[neww->numpoints]);
			neww->numpoints++;
			continue;
		}
	
		if (sides[i] == SIDE_FRONT)
		{
			VectorCopy (p1, neww->points[neww->numpoints]);
			neww->numpoints++;
		}
		
		if (sides[i+1] == SIDE_ON || sides[i+1] == sides[i])
			continue;
			
		if (neww->numpoints == MAX_POINTS_ON_FIXED_WINDING)
		{
			FreeStackWinding (neww, stack);
			return in;		// can't chop -- fall back to original
		}

	// generate a split point
		Vector& p2 = in->points[(i+1)%in->numpoints];
		
		dot = dists[i] / (dists[i]-dists[i+1]);
		for (j=0 ; j<3 ; j++)
		{	// avoid round off error when possible
			if (split->normal[j] == 1)
				mid[j] = split->dist;
			else if (split->normal[j] == -1)
				mid[j] = -split->dist;
			else
				mid[j] = p1[j] + dot*(p2[j]-p1[j]);
		}
			
		VectorCopy (mid, neww->points[neww->numpoints]);
		neww->numpoints++;
	}
	
// free the original winding
	FreeStackWinding (in, stack);
	
	return neww;
}

#ifdef _WIN32
#pragma warning (default:4701)
#endif

/*
==============
ClipToSeperators

Source, pass, and target are an ordering of portals.

Generates seperating planes canidates by taking two points from source and one
point from pass, and clips target by them.

If target is totally clipped away, that portal can not be seen through.

Normal clip keeps target on the same side as pass, which is correct if the
order goes source, pass, target.  If the order goes pass, source, target then
flipclip should be set.
==============
*/
winding_t	*ClipToSeperators (winding_t *source, winding_t *pass, winding_t *target, bool flipclip, pstack_t *stack)
{
	int			i, j, k, l;
	plane_t		plane;
	Vector		v1, v2;
	float		d;
	vec_t		length;
	int			counts[3];
	bool		fliptest;

// check all combinations	
	for (i=0 ; i<source->numpoints ; i++)
	{
		l = (i+1)%source->numpoints;
		VectorSubtract (source->points[l] , source->points[i], v1);

	// fing a vertex of pass that makes a plane that puts all of the
	// vertexes of pass on the front side and all of the vertexes of
	// source on the back side
		for (j=0 ; j<pass->numpoints ; j++)
		{
			VectorSubtract (pass->points[j], source->points[i], v2);

			plane.normal[0] = v1[1]*v2[2] - v1[2]*v2[1];
			plane.normal[1] = v1[2]*v2[0] - v1[0]*v2[2];
			plane.normal[2] = v1[0]*v2[1] - v1[1]*v2[0];
			
		// if points don't make a valid plane, skip it

			length = plane.normal[0] * plane.normal[0]
			+ plane.normal[1] * plane.normal[1]
			+ plane.normal[2] * plane.normal[2];
			
			if (length < ON_VIS_EPSILON)
				continue;

			length = 1/sqrt(length);
			
			plane.normal[0] *= length;
			plane.normal[1] *= length;
			plane.normal[2] *= length;

			plane.dist = DotProduct (pass->points[j], plane.normal);

		//
		// find out which side of the generated seperating plane has the
		// source portal
		//
#if 1
			fliptest = false;
			for (k=0 ; k<source->numpoints ; k++)
			{
				if (k == i || k == l)
					continue;
				d = DotProduct (source->points[k], plane.normal) - plane.dist;
				if (d < -ON_VIS_EPSILON)
				{	// source is on the negative side, so we want all
					// pass and target on the positive side
					fliptest = false;
					break;
				}
				else if (d > ON_VIS_EPSILON)
				{	// source is on the positive side, so we want all
					// pass and target on the negative side
					fliptest = true;
					break;
				}
			}
			if (k == source->numpoints)
				continue;		// planar with source portal
#else
			fliptest = flipclip;
#endif
		//
		// flip the normal if the source portal is backwards
		//
			if (fliptest)
			{
				VectorSubtract (vec3_origin, plane.normal, plane.normal);
				plane.dist = -plane.dist;
			}
#if 1
		//
		// if all of the pass portal points are now on the positive side,
		// this is the seperating plane
		//
			counts[0] = counts[1] = counts[2] = 0;
			for (k=0 ; k<pass->numpoints ; k++)
			{
				if (k==j)
					continue;
				d = DotProduct (pass->points[k], plane.normal) - plane.dist;
				if (d < -ON_VIS_EPSILON)
					break;
				else if (d > ON_VIS_EPSILON)
					counts[0]++;
				else
					counts[2]++;
			}
			if (k != pass->numpoints)
				continue;	// points on negative side, not a seperating plane
				
			if (!counts[0])
				continue;	// planar with seperating plane
#else
			k = (j+1)%pass->numpoints;
			d = DotProduct (pass->points[k], plane.normal) - plane.dist;
			if (d < -ON_VIS_EPSILON)
				continue;
			k = (j+pass->numpoints-1)%pass->numpoints;
			d = DotProduct (pass->points[k], plane.normal) - plane.dist;
			if (d < -ON_VIS_EPSILON)
				continue;			
#endif
		//
		// flip the normal if we want the back side
		//
			if (flipclip)
			{
				VectorSubtract (vec3_origin, plane.normal, plane.normal);
				plane.dist = -plane.dist;
			}
			
		//
		// clip target by the seperating plane
		//
			target = ChopWinding (target, stack, &plane);
			if (!target)
				return NULL;		// target is not visible

			// JAY: End the loop, no need to find additional separators on this edge ?
//			j = pass->numpoints;
		}
	}
	
	return target;
}


//-----------------------------------------------------------------------------
// Old Source compilers: separators made once per leaf
//
// The separating planes ClipToSeperators makes depend only on the source and pass windings,
// not on the target. RecursiveLeafFlow clips every portal of a leaf by the separators of the
// same source and pass (each time the source wasn't chopped for that portal), so they are made
// once, by ClipToSeperators' own code, kept in the order it makes them, and each target is
// chopped by them in that order until it is gone, as ClipToSeperators does: the same planes,
// the same windings, the same result, without making the planes again for every portal.
//-----------------------------------------------------------------------------
#define MAX_CACHED_SEPERATORS	64
#define MAX_SOA_POINTS			16

// The points of a winding, 4 at a time (the places after the last point repeat it, so testing
// them changes nothing).
struct soawinding_t
{
	int		numpoints;		// 0: more points than fit
	int		numvecs;
	__m128	x[MAX_SOA_POINTS/4], y[MAX_SOA_POINTS/4], z[MAX_SOA_POINTS/4];
};

static FLOW_NOINLINE void LoadWinding (const winding_t *w, soawinding_t *s)
{
	int n = w->numpoints;
	if (n > MAX_SOA_POINTS || n < 1)
	{
		s->numpoints = 0;
		return;
	}
	s->numpoints = n;
	s->numvecs = (n + 3) >> 2;
	const float *p = &w->points[0].x;
	int v = 0;
	for ( ; n >= 4 ; n -= 4, p += 12, v++)
	{
		__m128 a = _mm_loadu_ps (p), b = _mm_loadu_ps (p + 4), c = _mm_loadu_ps (p + 8);	// x0 y0 z0 x1, y1 z1 x2 y2, z2 x3 y3 z3
		__m128 e = _mm_shuffle_ps (b, c, _MM_SHUFFLE (2, 1, 3, 2));		// x2 y2 x3 y3
		__m128 f = _mm_shuffle_ps (a, b, _MM_SHUFFLE (1, 0, 2, 1));		// y0 z0 y1 z1
		s->x[v] = _mm_shuffle_ps (a, e, _MM_SHUFFLE (2, 0, 3, 0));
		s->y[v] = _mm_shuffle_ps (f, e, _MM_SHUFFLE (3, 1, 2, 0));
		s->z[v] = _mm_shuffle_ps (f, c, _MM_SHUFFLE (3, 0, 3, 1));
	}
	if (n)
	{	// (the places after the last point repeat it)
		const float *q = n > 1 ? p + 3 : p, *r = n > 2 ? p + 6 : q;
		__m128 c = _mm_load_ss (r), d = _mm_load_ss (r + 1), e = _mm_load_ss (r + 2);
		s->x[v] = _mm_movelh_ps (_mm_unpacklo_ps (_mm_load_ss (p), _mm_load_ss (q)), _mm_unpacklo_ps (c, c));
		s->y[v] = _mm_movelh_ps (_mm_unpacklo_ps (_mm_load_ss (p + 1), _mm_load_ss (q + 1)), _mm_unpacklo_ps (d, d));
		s->z[v] = _mm_movelh_ps (_mm_unpacklo_ps (_mm_load_ss (p + 2), _mm_load_ss (q + 2)), _mm_unpacklo_ps (e, e));
	}
}

// dot > ON_VIS_EPSILON and dot < -ON_VIS_EPSILON compare a float with the double 0.01; the float
// next to it is a little smaller, so the same comparison with that float gives the same answer
static const float s_visEps = 0.01f;

// a winding of the stack with these points
static winding_t *StoreWinding (const soawinding_t *s, pstack_t *stack)
{
	winding_t *w = AllocStackWinding (stack);
	const float *x = (const float *)s->x, *y = (const float *)s->y, *z = (const float *)s->z;
	w->numpoints = s->numpoints;
	for (int i=0 ; i<s->numpoints ; i++)
	{
		w->points[i].x = x[i];
		w->points[i].y = y[i];
		w->points[i].z = z[i];
	}
	return w;
}

// ChopWinding's first loop: how far the points are from the plane, and which are in front of it
// and which behind (a bit for each point)
struct windingsides_t
{
	__m128	dists[MAX_SOA_POINTS/4];
	int		front, back;
};

static FLOW_INLINE void WindingSides (const soawinding_t *w, const plane_t *split, windingsides_t *s)
{
	__m128 nx = _mm_set1_ps (split->normal.x), ny = _mm_set1_ps (split->normal.y), nz = _mm_set1_ps (split->normal.z);
	__m128 dist = _mm_set1_ps (split->dist);
	__m128 eps = _mm_set1_ps (s_visEps), neps = _mm_set1_ps (-s_visEps);
	int front = 0, back = 0;
	for (int i=0 ; i<w->numvecs ; i++)
	{
		__m128 d = _mm_add_ps (_mm_add_ps (_mm_mul_ps (w->x[i], nx), _mm_mul_ps (w->y[i], ny)), _mm_mul_ps (w->z[i], nz));
		d = _mm_sub_ps (d, dist);
		s->dists[i] = d;
		front |= _mm_movemask_ps (_mm_cmpgt_ps (d, eps)) << (i*4);
		back |= _mm_movemask_ps (_mm_cmplt_ps (d, neps)) << (i*4);
	}
	s->front = front;
	s->back = back;
}

// ChopWinding's second loop, from the distances WindingSides worked out: the part of in on the
// front side goes to out. false: it can't be chopped (too many points) and stays as it is.
static bool ChopSoa (const soawinding_t *in, const windingsides_t *s, const plane_t *split, soawinding_t *out)
{
	const float *x = (const float *)in->x, *y = (const float *)in->y, *z = (const float *)in->z, *dists = (const float *)s->dists;
	float *ox = (float *)out->x, *oy = (float *)out->y, *oz = (float *)out->z;
	const int n = in->numpoints;
	const Vector &normal = split->normal;
	const bool axial = normal.x == 1 || normal.x == -1 || normal.y == 1 || normal.y == -1 || normal.z == 1 || normal.z == -1;
	int num = 0;
	int front = s->front, back = s->back;
	for (int i=0 ; i<n ; i++, front >>= 1, back >>= 1)
	{
		if (num == MAX_POINTS_ON_FIXED_WINDING)
			return false;		// can't chop -- fall back to original
		int next = i + 1 == n ? 0 : i + 1;
		if (!(back & 1))
		{	// in front or on the plane
			ox[num] = x[i];
			oy[num] = y[i];
			oz[num] = z[i];
			num++;
			if (!(front & 1))
				continue;
			// the next one not behind: nothing to split
			if (!(s->back & (1 << next)))
				continue;
		}
		else if (!(s->front & (1 << next)))
			continue;
		if (num == MAX_POINTS_ON_FIXED_WINDING)
			return false;		// can't chop -- fall back to original

		// generate a split point
		float dot = dists[i] / (dists[i] - dists[next]);
		if (!axial)
		{
			ox[num] = x[i] + dot*(x[next]-x[i]);
			oy[num] = y[i] + dot*(y[next]-y[i]);
			oz[num] = z[i] + dot*(z[next]-z[i]);
		}
		else
		{	// avoid round off error when possible
			ox[num] = normal.x == 1 ? split->dist : normal.x == -1 ? -split->dist : x[i] + dot*(x[next]-x[i]);
			oy[num] = normal.y == 1 ? split->dist : normal.y == -1 ? -split->dist : y[i] + dot*(y[next]-y[i]);
			oz[num] = normal.z == 1 ? split->dist : normal.z == -1 ? -split->dist : z[i] + dot*(z[next]-z[i]);
		}
		num++;
	}
	out->numpoints = num;
	out->numvecs = (num + 3) >> 2;
	for (int i=num ; i & 3 ; i++)
	{
		ox[i] = ox[num-1];
		oy[i] = oy[num-1];
		oz[i] = oz[num-1];
	}
	return true;
}

// ChopWinding for a winding that was not loaded yet
static FLOW_NOINLINE winding_t *ChopOnce (winding_t *in, pstack_t *stack, plane_t *split)
{
	soawinding_t t, r;
	LoadWinding (in, &t);
	if (!t.numpoints)
		return ChopWinding (in, stack, split);
	windingsides_t s;
	WindingSides (&t, split, &s);
	if (!s.back)
		return in;		// completely on front side
	if (!s.front)
	{
		FreeStackWinding (in, stack);
		return NULL;
	}
	if (!ChopSoa (&t, &s, split, &r))
		return in;
	FreeStackWinding (in, stack);
	return StoreWinding (&r, stack);
}

struct sepcache_t
{
	int			count;		// -1: not begun, -2: more than fit (ClipToSeperators is used)
	int			nextEdge;	// the edges of source before this one are done
	float		slack;		// how far a distance of these points in floats can be off
	soawinding_t	source, pass;
	plane_t		planes[MAX_CACHED_SEPERATORS];
};

// How ClipToSeperators works, compiled for a 32-bit processor (as Valve's vvis is): the normals,
// the planes' distances and the chopping in floats, but the length of a normal and which side of
// the plane a point is on in doubles. The same is done here. For the sides, floats are enough
// unless the distance is about ON_VIS_EPSILON: only then it is worked out in doubles.
struct FLOW_ALIGN32 sepnormals_t
{
	float	x[8], y[8], z[8], dist[8];
};

static const double s_visEpsDouble = ON_VIS_EPSILON;

// Which of the 4 planes from first on have the point in front and which behind (a bit for each)
static FLOW_NOINLINE int ExactSides (const sepnormals_t *n, int first, float x, float y, float z)
{
	int sides = 0;
	const __m128d px = _mm_cvtps_pd (_mm_set1_ps (x)), py = _mm_cvtps_pd (_mm_set1_ps (y)), pz = _mm_cvtps_pd (_mm_set1_ps (z));
	const __m128d eps = _mm_set1_pd (s_visEpsDouble), neps = _mm_set1_pd (-s_visEpsDouble);
	for (int i=0 ; i<4 ; i+=2)
	{
#define FLOW_TWO( p ) _mm_cvtps_pd (_mm_castsi128_ps (_mm_loadl_epi64 ((const __m128i *)&(p)[first + i])))
		__m128d d = _mm_add_pd (_mm_add_pd (_mm_mul_pd (px, FLOW_TWO (n->x)), _mm_mul_pd (py, FLOW_TWO (n->y))), _mm_mul_pd (pz, FLOW_TWO (n->z)));
		d = _mm_sub_pd (d, FLOW_TWO (n->dist));
#undef FLOW_TWO
		sides |= _mm_movemask_pd (_mm_cmpgt_pd (d, eps)) << i;
		sides |= _mm_movemask_pd (_mm_cmplt_pd (d, neps)) << (i + 4);
	}
	return sides;
}

// keeps the planes whose bit is set, in order; false: they don't fit
static FLOW_INLINE bool KeepPlanes (sepcache_t *cache, const float *rows, int which)
{
	int count = cache->count;
	for ( ; which ; which >>= 1, rows += 4)
	{
		if (!(which & 1))
			continue;
		if (count == MAX_CACHED_SEPERATORS)
		{
			cache->count = -2;
			return false;
		}
		_mm_storeu_ps (&cache->planes[count++].normal.x, _mm_load_ps (rows));
	}
	cache->count = count;
	return true;
}

// ClipToSeperators' loop for one edge of source, with all points of pass at once and the chop
// replaced by keeping the plane: the same operations on the same numbers, in the same order.
static FLOW_NOINLINE void MakeEdgeSeperators (sepcache_t *cache, bool flipclip)
{
	const soawinding_t &src = cache->source, &pas = cache->pass;
	const float *sx = (const float *)src.x, *sy = (const float *)src.y, *sz = (const float *)src.z;
	const float *px = (const float *)pas.x, *py = (const float *)pas.y, *pz = (const float *)pas.z;
	const __m128 zero = _mm_setzero_ps ();
	const __m128 eps = _mm_set1_ps (s_visEps), neps = _mm_set1_ps (-s_visEps);
	const __m128 slack = _mm_load1_ps (&cache->slack);
	int i = cache->nextEdge++;
	int l = i + 1 == src.numpoints ? 0 : i + 1;
	__m128 ox = _mm_load1_ps (&sx[i]), oy = _mm_load1_ps (&sy[i]), oz = _mm_load1_ps (&sz[i]);
	__m128 v1x = _mm_sub_ps (_mm_load1_ps (&sx[l]), ox), v1y = _mm_sub_ps (_mm_load1_ps (&sy[l]), oy), v1z = _mm_sub_ps (_mm_load1_ps (&sz[l]), oz);
	sepnormals_t n;

	for (int v=0 ; v<pas.numvecs ; v++)
	{
		__m128 v2x = _mm_sub_ps (pas.x[v], ox), v2y = _mm_sub_ps (pas.y[v], oy), v2z = _mm_sub_ps (pas.z[v], oz);
		__m128 nx = _mm_sub_ps (_mm_mul_ps (v1y, v2z), _mm_mul_ps (v1z, v2y));
		__m128 ny = _mm_sub_ps (_mm_mul_ps (v1z, v2x), _mm_mul_ps (v1x, v2z));
		__m128 nz = _mm_sub_ps (_mm_mul_ps (v1x, v2y), _mm_mul_ps (v1y, v2x));

		// if points don't make a valid plane, skip it
		__m128 length;
		int valid = v == pas.numvecs - 1 ? (1 << (pas.numpoints - v*4)) - 1 : 15;
		{
			__m128d ax = _mm_cvtps_pd (nx), ay = _mm_cvtps_pd (ny), az = _mm_cvtps_pd (nz);
			__m128d a = _mm_add_pd (_mm_add_pd (_mm_mul_pd (ax, ax), _mm_mul_pd (ay, ay)), _mm_mul_pd (az, az));
			ax = _mm_cvtps_pd (_mm_movehl_ps (nx, nx));
			ay = _mm_cvtps_pd (_mm_movehl_ps (ny, ny));
			az = _mm_cvtps_pd (_mm_movehl_ps (nz, nz));
			__m128d b = _mm_add_pd (_mm_add_pd (_mm_mul_pd (ax, ax), _mm_mul_pd (ay, ay)), _mm_mul_pd (az, az));
			__m128d small = _mm_set1_pd (s_visEpsDouble), one = _mm_set1_pd (1.0);
			valid &= ~(_mm_movemask_pd (_mm_cmplt_pd (a, small)) | _mm_movemask_pd (_mm_cmplt_pd (b, small)) << 2);
			if (!valid)
				continue;
			length = _mm_movelh_ps (_mm_cvtpd_ps (_mm_div_pd (one, _mm_sqrt_pd (a))), _mm_cvtpd_ps (_mm_div_pd (one, _mm_sqrt_pd (b))));
		}
		nx = _mm_mul_ps (nx, length);
		ny = _mm_mul_ps (ny, length);
		nz = _mm_mul_ps (nz, length);
		__m128 dist = _mm_add_ps (_mm_add_ps (_mm_mul_ps (pas.x[v], nx), _mm_mul_ps (pas.y[v], ny)), _mm_mul_ps (pas.z[v], nz));
		_mm_store_ps (n.x, nx);
		_mm_store_ps (n.y, ny);
		_mm_store_ps (n.z, nz);
		_mm_store_ps (n.dist, dist);

#define FLOW_SIDES( X, Y, Z, k, gt, lt ) \
		{ \
			__m128 d = _mm_add_ps (_mm_add_ps (_mm_mul_ps (_mm_load1_ps (&X[k]), nx), _mm_mul_ps (_mm_load1_ps (&Y[k]), ny)), _mm_mul_ps (_mm_load1_ps (&Z[k]), nz)); \
			d = _mm_sub_ps (d, dist); \
			gt = _mm_movemask_ps (_mm_cmpgt_ps (d, eps)); \
			lt = _mm_movemask_ps (_mm_cmplt_ps (d, neps)); \
			d = _mm_max_ps (d, _mm_sub_ps (zero, d)); \
			d = _mm_sub_ps (d, eps); \
			d = _mm_max_ps (d, _mm_sub_ps (zero, d)); \
			if (_mm_movemask_ps (_mm_cmple_ps (d, slack)) & valid) \
			{ \
				lt = ExactSides (&n, 0, X[k], Y[k], Z[k]); \
				gt = lt & 15; \
				lt >>= 4; \
			} \
		}

		// which side of the plane has the source portal: its first point that isn't on it tells
		int told = 0, flip = 0;
		for (int k=0 ; k<src.numpoints ; k++)
		{
			if (k == i || k == l)
				continue;
			int gt, lt;
			FLOW_SIDES (sx, sy, sz, k, gt, lt);
			flip |= gt & ~told;
			told |= gt | lt;
			if (!(valid & ~told))
				break;
		}
		valid &= told;		// else planar with source portal
		if (!valid)
			continue;

		// flip the plane if the source portal is backwards
		if (flip)
		{
			__m128i bits = _mm_set_epi32 (8, 4, 2, 1);
			__m128 f = _mm_castsi128_ps (_mm_cmpeq_epi32 (_mm_and_si128 (_mm_set1_epi32 (flip), bits), bits));
			nx = _mm_or_ps (_mm_and_ps (f, _mm_sub_ps (zero, nx)), _mm_andnot_ps (f, nx));
			ny = _mm_or_ps (_mm_and_ps (f, _mm_sub_ps (zero, ny)), _mm_andnot_ps (f, ny));
			nz = _mm_or_ps (_mm_and_ps (f, _mm_sub_ps (zero, nz)), _mm_andnot_ps (f, nz));
			dist = _mm_xor_ps (dist, _mm_and_ps (f, _mm_castsi128_ps (_mm_set1_epi32 ((int)0x80000000))));
			_mm_store_ps (n.x, nx);
			_mm_store_ps (n.y, ny);
			_mm_store_ps (n.z, nz);
			_mm_store_ps (n.dist, dist);
		}

		// all of the other pass portal points must be on the positive side, not all on the plane
		int front = 0;
		for (int k=0 ; k<pas.numpoints ; k++)
		{
			int gt, lt;
			FLOW_SIDES (px, py, pz, k, gt, lt);
			int others = (k >> 2) == v ? ~(1 << (k & 3)) : ~0;	// (its own point doesn't count)
			front |= gt & others;
			valid &= ~(lt & others);
			if (!valid)
				break;
		}
#undef FLOW_SIDES
		valid &= front;
		if (!valid)
			continue;

		if (flipclip)
		{
			nx = _mm_sub_ps (zero, nx);
			ny = _mm_sub_ps (zero, ny);
			nz = _mm_sub_ps (zero, nz);
			dist = _mm_xor_ps (dist, _mm_castsi128_ps (_mm_set1_epi32 ((int)0x80000000)));
		}
		_MM_TRANSPOSE4_PS (nx, ny, nz, dist);
		float *rows = (float *)&n;
		_mm_store_ps (rows, nx);
		_mm_store_ps (rows + 4, ny);
		_mm_store_ps (rows + 8, nz);
		_mm_store_ps (rows + 12, dist);
		if (!KeepPlanes (cache, rows, valid))
			return;
	}
}

// ExactSides for 8 planes (AVX2)
static FLOW_NOINLINE FLOW_AVX2 int ExactSides8 (const sepnormals_t *n, const float *x, const float *y, const float *z)
{
	int sides = 0;
	const __m256d px = _mm256_cvtps_pd (_mm_broadcast_ss (x)), py = _mm256_cvtps_pd (_mm_broadcast_ss (y)), pz = _mm256_cvtps_pd (_mm_broadcast_ss (z));
	const __m256d eps = _mm256_broadcast_sd (&s_visEpsDouble), neps = _mm256_sub_pd (_mm256_setzero_pd (), eps);
	for (int i=0 ; i<8 ; i+=4)
	{
#define FLOW_FOUR( p ) _mm256_cvtps_pd (_mm256_castps256_ps128 (_mm256_broadcast_ps ((const __m128 *)&(p)[i])))
		__m256d d = _mm256_add_pd (_mm256_add_pd (_mm256_mul_pd (px, FLOW_FOUR (n->x)), _mm256_mul_pd (py, FLOW_FOUR (n->y))), _mm256_mul_pd (pz, FLOW_FOUR (n->z)));
		d = _mm256_sub_pd (d, FLOW_FOUR (n->dist));
#undef FLOW_FOUR
		sides |= _mm256_movemask_pd (_mm256_cmp_pd (d, eps, _CMP_GT_OQ)) << i;
		sides |= _mm256_movemask_pd (_mm256_cmp_pd (d, neps, _CMP_LT_OQ)) << (i + 8);
	}
	_mm256_zeroupper ();
	return sides;
}

// The planes MakeEdgeSeperators would make for two edges of source, both at once (AVX2), when
// pass has at most 4 points: they go to n (4 floats each), the return value tells which are
// separating planes. Only 256-bit operations are used: mixed with others, which the compiler
// encodes the old way in a 32-bit program, the processor waits at every change between them.
static FLOW_NOINLINE FLOW_AVX2 int TwoEdgesPlanes (const sepcache_t *cache, int i, bool flipclip, sepnormals_t *n)
{
	const soawinding_t &src = cache->source, &pas = cache->pass;
	const float *sx = (const float *)src.x, *sy = (const float *)src.y, *sz = (const float *)src.z;
	const float *px = (const float *)pas.x, *py = (const float *)pas.y, *pz = (const float *)pas.z;
	const __m256 zero = _mm256_setzero_ps ();
	const __m256 eps = _mm256_broadcast_ss (&s_visEps), slack = _mm256_broadcast_ss (&cache->slack);
	int l = i + 1, l2 = i + 2 == src.numpoints ? 0 : i + 2;
#define FLOW_PAIR( p, a, b ) _mm256_insertf128_ps (_mm256_castps128_ps256 (_mm_broadcast_ss (&p[a])), _mm_broadcast_ss (&p[b]), 1)
	__m256 ox = FLOW_PAIR (sx, i, l), oy = FLOW_PAIR (sy, i, l), oz = FLOW_PAIR (sz, i, l);
	__m256 v1x = _mm256_sub_ps (FLOW_PAIR (sx, l, l2), ox), v1y = _mm256_sub_ps (FLOW_PAIR (sy, l, l2), oy), v1z = _mm256_sub_ps (FLOW_PAIR (sz, l, l2), oz);
#undef FLOW_PAIR
	__m256 v2x = _mm256_sub_ps (_mm256_broadcast_ps (&pas.x[0]), ox), v2y = _mm256_sub_ps (_mm256_broadcast_ps (&pas.y[0]), oy), v2z = _mm256_sub_ps (_mm256_broadcast_ps (&pas.z[0]), oz);
	__m256 nx = _mm256_sub_ps (_mm256_mul_ps (v1y, v2z), _mm256_mul_ps (v1z, v2y));
	__m256 ny = _mm256_sub_ps (_mm256_mul_ps (v1z, v2x), _mm256_mul_ps (v1x, v2z));
	__m256 nz = _mm256_sub_ps (_mm256_mul_ps (v1x, v2y), _mm256_mul_ps (v1y, v2x));

	int valid = (1 << pas.numpoints) - 1;
	valid |= valid << 4;
	__m256 length;
	{
		__m256d ax = _mm256_cvtps_pd (_mm256_castps256_ps128 (nx)), ay = _mm256_cvtps_pd (_mm256_castps256_ps128 (ny)), az = _mm256_cvtps_pd (_mm256_castps256_ps128 (nz));
		__m256d a = _mm256_add_pd (_mm256_add_pd (_mm256_mul_pd (ax, ax), _mm256_mul_pd (ay, ay)), _mm256_mul_pd (az, az));
		ax = _mm256_cvtps_pd (_mm256_extractf128_ps (nx, 1));
		ay = _mm256_cvtps_pd (_mm256_extractf128_ps (ny, 1));
		az = _mm256_cvtps_pd (_mm256_extractf128_ps (nz, 1));
		__m256d b = _mm256_add_pd (_mm256_add_pd (_mm256_mul_pd (ax, ax), _mm256_mul_pd (ay, ay)), _mm256_mul_pd (az, az));
		__m256d small = _mm256_broadcast_sd (&s_visEpsDouble), one = _mm256_set1_pd (1.0);
		valid &= ~(_mm256_movemask_pd (_mm256_cmp_pd (a, small, _CMP_LT_OQ)) | _mm256_movemask_pd (_mm256_cmp_pd (b, small, _CMP_LT_OQ)) << 4);
		length = _mm256_insertf128_ps (_mm256_castps128_ps256 (_mm256_cvtpd_ps (_mm256_div_pd (one, _mm256_sqrt_pd (a)))), _mm256_cvtpd_ps (_mm256_div_pd (one, _mm256_sqrt_pd (b))), 1);
	}
	nx = _mm256_mul_ps (nx, length);
	ny = _mm256_mul_ps (ny, length);
	nz = _mm256_mul_ps (nz, length);
	__m256 dist = _mm256_add_ps (_mm256_add_ps (_mm256_mul_ps (_mm256_broadcast_ps (&pas.x[0]), nx), _mm256_mul_ps (_mm256_broadcast_ps (&pas.y[0]), ny)), _mm256_mul_ps (_mm256_broadcast_ps (&pas.z[0]), nz));
	_mm256_store_ps (n->x, nx);
	_mm256_store_ps (n->y, ny);
	_mm256_store_ps (n->z, nz);
	_mm256_store_ps (n->dist, dist);

#define FLOW_SIDES( X, Y, Z, k, gt, lt ) \
	{ \
		__m256 d = _mm256_add_ps (_mm256_add_ps (_mm256_mul_ps (_mm256_broadcast_ss (&X[k]), nx), _mm256_mul_ps (_mm256_broadcast_ss (&Y[k]), ny)), _mm256_mul_ps (_mm256_broadcast_ss (&Z[k]), nz)); \
		d = _mm256_sub_ps (d, dist); \
		__m256 m = _mm256_sub_ps (zero, d); \
		gt = _mm256_movemask_ps (_mm256_cmp_ps (d, eps, _CMP_GT_OQ)); \
		lt = _mm256_movemask_ps (_mm256_cmp_ps (m, eps, _CMP_GT_OQ)); \
		d = _mm256_sub_ps (_mm256_max_ps (d, m), eps); \
		d = _mm256_max_ps (d, _mm256_sub_ps (zero, d)); \
		if (_mm256_movemask_ps (_mm256_cmp_ps (d, slack, _CMP_LE_OQ)) & valid) \
		{ \
			lt = ExactSides8 (n, &X[k], &Y[k], &Z[k]); \
			gt = lt & 255; \
			lt >>= 8; \
		} \
	}

	int told = 0, flip = 0;
	for (int k=0 ; k<src.numpoints ; k++)
	{
		// (a point of an edge doesn't count for that edge)
		int use = (k == i || k == l ? 0 : 15) | (k == l || k == l2 ? 0 : 240);
		if (!use)
			continue;
		int gt, lt;
		FLOW_SIDES (sx, sy, sz, k, gt, lt);
		flip |= gt & use & ~told;
		told |= (gt | lt) & use;
	}
	valid &= told;		// else planar with source portal
	if (valid)
	{
		const __m256 sign = _mm256_castsi256_ps (_mm256_set1_epi32 ((int)0x80000000));
		__m256i bits = _mm256_setr_epi32 (1, 2, 4, 8, 16, 32, 64, 128);
		__m256 f = _mm256_castsi256_ps (_mm256_cmpeq_epi32 (_mm256_and_si256 (_mm256_set1_epi32 (flip), bits), bits));
		nx = _mm256_blendv_ps (nx, _mm256_sub_ps (zero, nx), f);
		ny = _mm256_blendv_ps (ny, _mm256_sub_ps (zero, ny), f);
		nz = _mm256_blendv_ps (nz, _mm256_sub_ps (zero, nz), f);
		dist = _mm256_xor_ps (dist, _mm256_and_ps (f, sign));
		_mm256_store_ps (n->x, nx);
		_mm256_store_ps (n->y, ny);
		_mm256_store_ps (n->z, nz);
		_mm256_store_ps (n->dist, dist);

		int front = 0;
		for (int k=0 ; k<pas.numpoints ; k++)
		{
			int gt, lt;
			FLOW_SIDES (px, py, pz, k, gt, lt);
			int others = ~(17 << k);	// (its own point doesn't count)
			front |= gt & others;
			valid &= ~(lt & others);
		}
		valid &= front;
		if (valid)
		{
			if (flipclip)
			{
				nx = _mm256_sub_ps (zero, nx);
				ny = _mm256_sub_ps (zero, ny);
				nz = _mm256_sub_ps (zero, nz);
				dist = _mm256_xor_ps (dist, sign);
			}
			__m256 a = _mm256_unpacklo_ps (nx, ny), b = _mm256_unpackhi_ps (nx, ny), c = _mm256_unpacklo_ps (nz, dist), e = _mm256_unpackhi_ps (nz, dist);
			__m256 r0 = _mm256_shuffle_ps (a, c, 0x44), r1 = _mm256_shuffle_ps (a, c, 0xEE), r2 = _mm256_shuffle_ps (b, e, 0x44), r3 = _mm256_shuffle_ps (b, e, 0xEE);
			float *rows = (float *)n;
			_mm256_store_ps (rows, _mm256_permute2f128_ps (r0, r1, 0x20));
			_mm256_store_ps (rows + 8, _mm256_permute2f128_ps (r2, r3, 0x20));
			_mm256_store_ps (rows + 16, _mm256_permute2f128_ps (r0, r1, 0x31));
			_mm256_store_ps (rows + 24, _mm256_permute2f128_ps (r2, r3, 0x31));
		}
	}
#undef FLOW_SIDES
	_mm256_zeroupper ();
	return valid;
}

static FLOW_NOINLINE void MakeTwoEdgesSeperators (sepcache_t *cache, bool flipclip)
{
	sepnormals_t n;
	int i = cache->nextEdge;
	cache->nextEdge += 2;
	int which = TwoEdgesPlanes (cache, i, flipclip, &n);
	if (which)
		KeepPlanes (cache, (const float *)&n, which);
}

// whether the processor and Windows can do AVX2
static bool HasAVX2 ()
{
	unsigned int r[4];
#if defined( _MSC_VER )
	__cpuid ((int *)r, 0);
	if (r[0] < 7)
		return false;
	__cpuid ((int *)r, 1);
#else
	if (__get_cpuid_max (0, NULL) < 7)
		return false;
	__cpuid (1, r[0], r[1], r[2], r[3]);
#endif
	if ((r[2] & (1 << 27)) == 0 || (r[2] & (1 << 28)) == 0)
		return false;		// no XGETBV or no AVX
	unsigned int lo;
#if defined( _MSC_VER )
	lo = (unsigned int)_xgetbv (0);
	__cpuidex ((int *)r, 7, 0);
#else
	unsigned int hi;
	__asm__ __volatile__ ("xgetbv" : "=a" (lo), "=d" (hi) : "c" (0));
	__cpuid_count (7, 0, r[0], r[1], r[2], r[3]);
#endif
	return (lo & 6) == 6 && (r[1] & (1 << 5)) != 0;
}
// Only used when it is asked for (vvis -avx2): it is a little faster still, but these instructions
// make the processor draw more power, for as long as vvis runs.
static bool s_useAVX2 =
#ifdef VISBENCH
	getenv ("VISBENCH_AVX2") && HasAVX2 ();
#else
	false;
#endif

// false: this processor or Windows can't
bool UseAVX2 ()
{
	s_useAVX2 = HasAVX2 ();
	return s_useAVX2;
}

// How far a point's distance from a plane, worked out in floats, can be off: each product and sum
// is rounded by at most 2^-24 of itself, and together they are at most the length of the point (at
// most the square root of 3 times its biggest coordinate) for a normal of length 1.
static float DistanceSlack (const soawinding_t *a, const soawinding_t *b)
{
	__m128 big = _mm_setzero_ps (), zero = _mm_setzero_ps ();
	for (int w=0 ; w<2 ; w++, a=b)
	{
		for (int i=0 ; i<a->numvecs ; i++)
		{
			__m128 lo = _mm_min_ps (_mm_min_ps (a->x[i], a->y[i]), a->z[i]);
			__m128 hi = _mm_max_ps (_mm_max_ps (a->x[i], a->y[i]), a->z[i]);
			big = _mm_max_ps (big, _mm_max_ps (hi, _mm_sub_ps (zero, lo)));
		}
	}
	big = _mm_max_ps (big, _mm_movehl_ps (big, big));
	big = _mm_max_ss (big, _mm_shuffle_ps (big, big, 1));
	float f;
	_mm_store_ss (&f, big);
	return f * 3.3e-7f + 1e-7f;
}

// ClipToSeperators with the planes made once, an edge or two at a time when a target needs them
static FLOW_NOINLINE winding_t *ClipToCachedSeperators (sepcache_t *cache, winding_t *source, winding_t *pass, winding_t *target, bool flipclip, pstack_t *stack)
{
	if (cache->count == -1)
	{
		LoadWinding (source, &cache->source);
		LoadWinding (pass, &cache->pass);
		cache->count = cache->source.numpoints && cache->pass.numpoints ? 0 : -2;
		cache->nextEdge = 0;
		if (!cache->count)
			cache->slack = DistanceSlack (&cache->source, &cache->pass);
	}
	soawinding_t buf[2];
	soawinding_t *t = &buf[0], *other = &buf[1];
	LoadWinding (target, t);
	if (cache->count < 0 || !t->numpoints)
		return ClipToSeperators (source, pass, target, flipclip, stack);

	bool chopped = false;
	windingsides_t sides;
	for (int i=0 ; ; i++)
	{
		while (i >= cache->count)
		{
			if (cache->nextEdge >= cache->source.numpoints)
			{
				if (!chopped)
					return target;
				FreeStackWinding (target, stack);
				return StoreWinding (t, stack);
			}
			if (s_useAVX2 && cache->pass.numpoints <= 4 && cache->nextEdge + 2 <= cache->source.numpoints)
				MakeTwoEdgesSeperators (cache, flipclip);
			else
				MakeEdgeSeperators (cache, flipclip);
			if (cache->count == -2)
				return ClipToSeperators (source, pass, target, flipclip, stack);
		}
		const plane_t *split = &cache->planes[i];
		WindingSides (t, split, &sides);
		if (!sides.back)
			continue;		// completely on front side
		if (!sides.front)
		{
			FreeStackWinding (target, stack);
			return NULL;	// target is not visible
		}
		if (ChopSoa (t, &sides, split, other))
		{
			soawinding_t *swap = t;
			t = other;
			other = swap;
			chopped = true;
		}
	}
}


// the same for a source that was chopped for this portal: planes used once (not inlined, so the
// planes are not in the recursion's stack frames)
static FLOW_NOINLINE winding_t *ClipOnce (winding_t *source, winding_t *pass, winding_t *target, bool flipclip, pstack_t *stack)
{
	sepcache_t cache;
	cache.count = -1;
	return ClipToCachedSeperators (&cache, source, pass, target, flipclip, stack);
}


// The caches live outside the recursion's stack frames, so a flow can go exactly as deep as
// in Valve's vvis before running out of thread stack: one pair of caches per depth, per thread,
// made when first needed and kept for the whole run.
#define MAX_SEP_LEVELS		2048
#define MAX_FLOW_THREADS	64

struct sepstore_t
{
	sepcache_t	*levels[MAX_SEP_LEVELS];
};

static sepstore_t *s_sepStores[MAX_FLOW_THREADS];

static sepstore_t *GetSeperatorStore (int iThread)
{
	if (iThread < 0 || iThread >= MAX_FLOW_THREADS)
		return NULL;
	if (!s_sepStores[iThread])
		s_sepStores[iThread] = (sepstore_t *)calloc (1, sizeof(sepstore_t));
	return s_sepStores[iThread];
}

// the two caches of a depth; NULL: no caching there
static sepcache_t *GetSeperatorCaches (sepstore_t *store, int depth)
{
	if (!store || depth >= MAX_SEP_LEVELS)
		return NULL;
	if (!store->levels[depth])
		store->levels[depth] = (sepcache_t *)_mm_malloc (2 * sizeof(sepcache_t), 16);
	return store->levels[depth];
}


//-----------------------------------------------------------------------------
// Old Source compilers: the "might see" bits, 16 bytes at a time and only where they can be
// set
//
// Each stack keeps the range of 8 byte words its mightsee can have bits in; outside it every
// bit is 0 (an AND with the previous stack's bits), so nothing outside it is read or written.
// The bits themselves are the same as Valve's loop makes.
//-----------------------------------------------------------------------------

// the range of 8 byte words of bits that has bits set ([*pLo, *pHi), empty: lo == hi)
static void BitRange (const byte *bits, int numwords, int *pLo, int *pHi)
{
	const unsigned int *w = (const unsigned int *)bits;
	int lo = 0, hi = numwords;
	while (lo < hi && !(w[lo*2] | w[lo*2+1]))
		lo++;
	while (hi > lo && !(w[hi*2-2] | w[hi*2-1]))
		hi--;
	*pLo = lo;
	*pHi = hi;
}

// might = prev & test over the words [lo, hi); the range of might's set words comes back in
// *pLo, *pHi; returns whether might has a bit vis hasn't
static FLOW_NOINLINE bool MightSee (const byte *prev, const byte *test, const byte *vis, byte *might, int lo, int hi, int *pLo, int *pHi)
{
	const __m128i zero = _mm_setzero_si128();
	__m128i more = zero;
	int first = hi, last = lo;
	int w = lo;
	for ( ; w + 2 <= hi ; w += 2)
	{
		__m128i m = _mm_and_si128 (_mm_loadu_si128 ((const __m128i *)(prev + w*8)), _mm_loadu_si128 ((const __m128i *)(test + w*8)));
		_mm_storeu_si128 ((__m128i *)(might + w*8), m);
		more = _mm_or_si128 (more, _mm_andnot_si128 (_mm_loadu_si128 ((const __m128i *)(vis + w*8)), m));
		int zeroMask = _mm_movemask_epi8 (_mm_cmpeq_epi8 (m, zero));
		if (zeroMask != 0xFFFF)
		{
			if (first == hi)
				first = (zeroMask & 0x00FF) != 0x00FF ? w : w + 1;
			last = (zeroMask & 0xFF00) != 0xFF00 ? w + 2 : w + 1;
		}
	}
	if (w < hi)
	{
		__m128i m = _mm_and_si128 (_mm_loadl_epi64 ((const __m128i *)(prev + w*8)), _mm_loadl_epi64 ((const __m128i *)(test + w*8)));
		_mm_storel_epi64 ((__m128i *)(might + w*8), m);
		more = _mm_or_si128 (more, _mm_andnot_si128 (_mm_loadl_epi64 ((const __m128i *)(vis + w*8)), m));
		if ((_mm_movemask_epi8 (_mm_cmpeq_epi8 (m, zero)) & 0x00FF) != 0x00FF)
		{
			if (first == hi)
				first = w;
			last = w + 1;
		}
	}
	if (first == hi)
	{
		first = last = lo;		// none set
	}
	*pLo = first;
	*pHi = last;
	return _mm_movemask_epi8 (_mm_cmpeq_epi8 (more, zero)) != 0xFFFF;
}


//-----------------------------------------------------------------------------
// Old Source compilers: when there are no portals left to hand out, the threads that are
// done help the ones still working
//
// vvis hands the portals out in order, the hardest last, so at the end a few threads work on
// the hardest portals while the others have nothing to do. Then a thread working on a portal
// gives the portals it would flow into next to the waiting threads (a copy of its stack: the
// mightsee bits and the source and pass windings) instead of flowing into them itself. A
// portal's visible portals are all the portals any of its flows reach, whichever thread runs
// them and in whichever order (a flow is only skipped when it can't reach any portal not
// already marked), and a portal is marked done only when all of its flows are finished.
//-----------------------------------------------------------------------------
#if defined( _MSC_VER )
static inline long FlowAtomicAdd( volatile long *p, long value ) { return _InterlockedExchangeAdd( p, value ) + value; }
static inline void FlowAtomicOrByte( byte *p, byte value ) { _InterlockedOr8( (volatile char *)p, (char)value ); }
#else
static inline long FlowAtomicAdd( volatile long *p, long value ) { return __sync_add_and_fetch( p, value ); }
static inline void FlowAtomicOrByte( byte *p, byte value ) { __sync_fetch_and_or( p, value ); }
#endif

#define MAX_FLOW_TASKS	1024

struct flowtask_t
{
	portal_t	*base;
	int			leafnum;
	int			lo, hi;
	pstack_t	frame;
};

static volatile long	s_flowTotal;		// portals handed out; 0: no sharing (MPI, trace)
static volatile long	s_flowStarted;
static volatile long	s_flowDone;
static volatile long	s_idleThreads;
static volatile long	s_queuedTasks;
static volatile long	*s_pendingTasks;	// per portal: its flows given to other threads, not done yet
static flowtask_t		*s_tasks[MAX_FLOW_TASKS];
static CThreadFastMutex	s_taskMutex;

#ifdef VISBENCH
bool g_bBenchIgnoreDone = false;	// benchmark only: the result doesn't depend on timing
volatile long g_nBenchGivenFlows = 0;
#define PORTAL_IS_DONE( p )	( (p)->status == stat_done && !g_bBenchIgnoreDone )
#else
#define PORTAL_IS_DONE( p )	( (p)->status == stat_done )
#endif

void RecursiveLeafFlow (int leafnum, threaddata_t *thread, pstack_t *prevstack, int prevLo, int prevHi, sepstore_t *store, int depth);

// called before the portals are handed out to the threads
void PortalFlowSetup (int count)
{
	s_flowTotal = 0;
	s_flowStarted = 0;
	s_flowDone = 0;
	s_idleThreads = 0;
	s_queuedTasks = 0;
	free ((void *)s_pendingTasks);
	s_pendingTasks = (volatile long *)calloc (g_numportals*2, sizeof(long));
	if (s_pendingTasks)
		s_flowTotal = count;
}

static bool CopyFlowWinding (winding_t *w, winding_t *keep, winding_t *dest, winding_t **out)
{
	if (w == keep)
	{
		*out = w;		// a portal's own winding: never changes
		return true;
	}
	if (w->numpoints > MAX_POINTS_ON_FIXED_WINDING)
		return false;
	dest->original = w->original;
	dest->numpoints = w->numpoints;
	memcpy (dest->points, w->points, w->numpoints * sizeof(Vector));
	*out = dest;
	return true;
}

// gives the flow into leafnum from stack to a waiting thread; false: not given (not inlined,
// so it adds nothing to the recursion's stack frames)
static FLOW_NOINLINE bool GiveFlow (int leafnum, threaddata_t *thread, pstack_t *stack, int lo, int hi)
{
	flowtask_t *task = (flowtask_t *)malloc (sizeof(flowtask_t));
	if (!task)
		return false;
	pstack_t *frame = &task->frame;
	if (!CopyFlowWinding (stack->source, thread->base->winding, &frame->windings[0], &frame->source) ||
		!CopyFlowWinding (stack->pass, stack->portal->winding, &frame->windings[1], &frame->pass))
	{
		free (task);
		return false;
	}
	task->base = thread->base;
	task->leafnum = leafnum;
	task->lo = lo;
	task->hi = hi;
	frame->next = NULL;
	frame->leaf = stack->leaf;
	frame->portal = stack->portal;
	frame->portalplane = stack->portalplane;
	frame->freewindings[0] = frame->freewindings[1] = frame->freewindings[2] = 0;
	if (hi > lo)
		memcpy (frame->mightsee + lo*8, stack->mightsee + lo*8, (hi - lo)*8);

	int basenum = thread->base - portals;
	FlowAtomicAdd (&s_pendingTasks[basenum], 1);
	{
		AUTO_LOCK_FM (s_taskMutex);
		if (s_queuedTasks < MAX_FLOW_TASKS)
		{
			s_tasks[s_queuedTasks] = task;
			s_queuedTasks = s_queuedTasks + 1;
#ifdef VISBENCH
			g_nBenchGivenFlows++;
#endif
			return true;
		}
	}
	FlowAtomicAdd (&s_pendingTasks[basenum], -1);
	free (task);
	return false;
}

// flows into leafnum, or gives it to a waiting thread
static inline void FlowInto (int leafnum, threaddata_t *thread, pstack_t *stack, int lo, int hi, sepstore_t *store, int depth)
{
	if (s_flowTotal && s_idleThreads > s_queuedTasks && GiveFlow (leafnum, thread, stack, lo, hi))
		return;
	RecursiveLeafFlow (leafnum, thread, stack, lo, hi, store, depth);
}

// runs a flow another thread gave; false: there is none
static bool RunGivenFlow (int iThread)
{
	flowtask_t *task = NULL;
	if (s_queuedTasks)
	{
		AUTO_LOCK_FM (s_taskMutex);
		if (s_queuedTasks)
		{
			s_queuedTasks = s_queuedTasks - 1;
			task = s_tasks[s_queuedTasks];
		}
	}
	if (!task)
		return false;

	FlowAtomicAdd (&s_idleThreads, -1);

	threaddata_t *data = (threaddata_t *)malloc (sizeof(threaddata_t));
	if (!data)
		Error ("Out of memory. RunGivenFlow");
	data->base = task->base;
	data->c_chains = 0;
	data->pstack_head.next = NULL;
	data->pstack_head.leaf = NULL;
	data->pstack_head.portal = task->base;
	data->pstack_head.source = task->base->winding;
	data->pstack_head.pass = NULL;
	data->pstack_head.portalplane = task->base->plane;

	RecursiveLeafFlow (task->leafnum, data, &task->frame, task->lo, task->hi, GetSeperatorStore (iThread), 0);

	FlowAtomicAdd (&s_pendingTasks[task->base - portals], -1);
	free (data);
	free (task);

	FlowAtomicAdd (&s_idleThreads, 1);
	return true;
}

// waits, running given flows, until *count is 0 (a portal's given flows), or until all portals
// are done (count NULL)
static void HelpWithFlows (int iThread, volatile long *count)
{
	FlowAtomicAdd (&s_idleThreads, 1);
	for (;;)
	{
		if (count ? *count <= 0 : s_flowDone >= s_flowTotal)
			break;
		if (!RunGivenFlow (iThread))
			ThreadSleep (1);
	}
	FlowAtomicAdd (&s_idleThreads, -1);
}


class CPortalTrace
{
public:
	CUtlVector<Vector>	m_list;
	CThreadFastMutex	m_mutex;
} g_PortalTrace;

void WindingCenter (winding_t *w, Vector &center)
{
	int		i;
	float	scale;

	VectorCopy (vec3_origin, center);
	for (i=0 ; i<w->numpoints ; i++)
		VectorAdd (w->points[i], center, center);

	scale = 1.0/w->numpoints;
	VectorScale (center, scale, center);
}

Vector ClusterCenter( int cluster )
{
	Vector mins, maxs;
	ClearBounds(mins, maxs);
	int count = leafs[cluster].portals.Count();
	for ( int i = 0; i < count; i++ )
	{
		winding_t *w = leafs[cluster].portals[i]->winding;
		for ( int j = 0; j < w->numpoints; j++ )
		{
			AddPointToBounds( w->points[j], mins, maxs );
		}
	}
	return (mins + maxs) * 0.5f;
}


void DumpPortalTrace( pstack_t *pStack )
{
	AUTO_LOCK_FM(g_PortalTrace.m_mutex);
	if ( g_PortalTrace.m_list.Count() )
		return;

	Warning("Dumped cluster trace!!!\n");
	Vector	mid;
	mid = ClusterCenter( g_TraceClusterStart );
	g_PortalTrace.m_list.AddToTail(mid);
	for ( ; pStack != NULL; pStack = pStack->next )
	{
		winding_t *w = pStack->pass ? pStack->pass : pStack->portal->winding;
		WindingCenter (w, mid);
		g_PortalTrace.m_list.AddToTail(mid);
		for ( int i = 0; i < w->numpoints; i++ )
		{
			g_PortalTrace.m_list.AddToTail(w->points[i]);
			g_PortalTrace.m_list.AddToTail(mid);
		}
		for ( int i = 0; i < w->numpoints; i++ )
		{
			g_PortalTrace.m_list.AddToTail(w->points[i]);
		}
		g_PortalTrace.m_list.AddToTail(w->points[0]);
		g_PortalTrace.m_list.AddToTail(mid);
	}
	mid = ClusterCenter( g_TraceClusterStop );
	g_PortalTrace.m_list.AddToTail(mid);
}

void WritePortalTrace( const char *source )
{
	Vector	mid;
	FILE	*linefile;
	char	filename[1024];

	if ( !g_PortalTrace.m_list.Count() )
	{
		Warning("No trace generated from %d to %d\n", g_TraceClusterStart, g_TraceClusterStop );
		return;
	}

	sprintf (filename, "%s.lin", source);
	linefile = fopen (filename, "w");
	if (!linefile)
		Error ("Couldn't open %s\n", filename);

	for ( int i = 0; i < g_PortalTrace.m_list.Count(); i++ )
	{
		Vector p = g_PortalTrace.m_list[i];
		fprintf (linefile, "%f %f %f\n", p[0], p[1], p[2]);
	}
	fclose (linefile);
	Warning("Wrote %s!!!\n", filename);
}

/*
==================
RecursiveLeafFlow

Flood fill through the leafs
If src_portal is NULL, this is the originating leaf
==================
*/
void RecursiveLeafFlow (int leafnum, threaddata_t *thread, pstack_t *prevstack, int prevLo, int prevHi, sepstore_t *store, int depth)
{
	pstack_t	stack;
	portal_t	*p;
	plane_t		backplane;
	leaf_t 		*leaf;
	int			i;
	byte		*test;
	bool		more;
	int			pnum;
	int			mightLo, mightHi;

	// Early-out if we're a VMPI worker that's told to exit. If we don't do this here, then the
	// worker might spin its wheels for a while on an expensive work unit and not be available to the pool.
	// This is pretty common in vis.
	if ( g_bVMPIEarlyExit )
		return;

	if ( leafnum == g_TraceClusterStop )
	{
		DumpPortalTrace(&thread->pstack_head);
		return;
	}
	thread->c_chains++;

	leaf = &leafs[leafnum];

	prevstack->next = &stack;

	stack.next = NULL;
	stack.leaf = leaf;
	stack.portal = NULL;

	// Old Source compilers: the separators of this leaf's source and pass, made when first
	// needed
	sepcache_t	*sep = GetSeperatorCaches (store, depth);
	if (sep)
	{
		sep[0].count = -1;
		sep[1].count = -1;
	}
	
	// check all portals for flowing into other leafs	
	for (i=0 ; i<leaf->portals.Count() ; i++)
	{

		p = leaf->portals[i];
		pnum = p - portals;

		// Old Source compilers: outside its range, prevstack's bits are 0
		if ( (pnum >> 6) < prevLo || (pnum >> 6) >= prevHi || ! (prevstack->mightsee[pnum >> 3] & (1<<(pnum&7)) ) )
		{
			continue;	// can't possibly see it
		}

		// if the portal can't see anything we haven't allready seen, skip it
		if (PORTAL_IS_DONE (p))
		{
			test = p->portalvis;
		}
		else
		{
			test = p->portalflood;
		}

		more = MightSee (prevstack->mightsee, test, thread->base->portalvis, stack.mightsee, prevLo, prevHi, &mightLo, &mightHi);
		
		if ( !more && CheckBit( thread->base->portalvis, pnum ) )
		{	// can't see anything new
			continue;
		}

		// get plane of portal, point normal into the neighbor leaf
		stack.portalplane = p->plane;
		VectorSubtract (vec3_origin, p->plane.normal, backplane.normal);
		backplane.dist = -p->plane.dist;
		
		stack.portal = p;
		stack.next = NULL;
		stack.freewindings[0] = 1;
		stack.freewindings[1] = 1;
		stack.freewindings[2] = 1;
		
		float d = DotProduct (p->origin, thread->pstack_head.portalplane.normal);
		d -= thread->pstack_head.portalplane.dist;
		if (d < -p->radius)
		{
			continue;
		}
		else if (d > p->radius)
		{
			stack.pass = p->winding;
		}
		else	
		{
			stack.pass = ChopOnce (p->winding, &stack, &thread->pstack_head.portalplane);
			if (!stack.pass)
				continue;
		}


		d = DotProduct (thread->base->origin, p->plane.normal);
		d -= p->plane.dist;
		if (d > thread->base->radius)
		{
			continue;
		}
		else if (d < -thread->base->radius)
		{
			stack.source = prevstack->source;
		}
		else	
		{
			stack.source = ChopOnce (prevstack->source, &stack, &backplane);
			if (!stack.source)
				continue;
		}


		if (!prevstack->pass)
		{	// the second leaf can only be blocked if coplanar

			// mark the portal as visible (Old Source compilers: other threads can mark this
			// portal's bits too)
			FlowAtomicOrByte (&thread->base->portalvis[pnum >> 3], (byte)(1 << (pnum & 7)));

			FlowInto (p->leaf, thread, &stack, mightLo, mightHi, store, depth + 1);
			continue;
		}

		if (sep && stack.source == prevstack->source)
		{
			// Old Source compilers: the same source and pass as the leaf's other portals
			stack.pass = ClipToCachedSeperators (&sep[0], stack.source, prevstack->pass, stack.pass, false, &stack);
			if (!stack.pass)
				continue;

			stack.pass = ClipToCachedSeperators (&sep[1], prevstack->pass, stack.source, stack.pass, true, &stack);
			if (!stack.pass)
				continue;
		}
		else
		{
			stack.pass = ClipOnce (stack.source, prevstack->pass, stack.pass, false, &stack);
			if (!stack.pass)
				continue;
		
			stack.pass = ClipOnce (prevstack->pass, stack.source, stack.pass, true, &stack);
			if (!stack.pass)
				continue;
		}

		// mark the portal as visible (Old Source compilers: other threads can mark this
		// portal's bits too)
		FlowAtomicOrByte (&thread->base->portalvis[pnum >> 3], (byte)(1 << (pnum & 7)));

		// flow through it for real
		FlowInto (p->leaf, thread, &stack, mightLo, mightHi, store, depth + 1);
	}	
}


/*
===============
PortalFlow

generates the portalvis bit vector
===============
*/
void PortalFlow (int iThread, int portalnum)
{
	threaddata_t	data;
	int				i;
	portal_t		*p;
	int				c_might, c_can;

	p = sorted_portals[portalnum];
	p->status = stat_working;

	if (s_flowTotal)
		FlowAtomicAdd (&s_flowStarted, 1);
				
	c_might = CountBits (p->portalflood, g_numportals*2);

	memset (&data, 0, sizeof(data));
	data.base = p;
	
	data.pstack_head.portal = p;
	data.pstack_head.source = p->winding;
	data.pstack_head.portalplane = p->plane;
	for (i=0 ; i<portallongs ; i++)
		((long *)data.pstack_head.mightsee)[i] = ((long *)p->portalflood)[i];

	// Old Source compilers: the words of mightsee that have bits
	int lo, hi;
	BitRange (data.pstack_head.mightsee, portalbytes / 8, &lo, &hi);

	RecursiveLeafFlow (p->leaf, &data, &data.pstack_head, lo, hi, GetSeperatorStore (iThread), 0);

	// Old Source compilers: the flows given to other threads finish first
	if (s_flowTotal)
		HelpWithFlows (iThread, &s_pendingTasks[p - portals]);

	p->status = stat_done;

	c_can = CountBits (p->portalvis, g_numportals*2);

	qprintf ("portal:%4i  mightsee:%4i  cansee:%4i (%i chains)\n", 
		(int)(p - portals),	c_might, c_can, data.c_chains);

	// Old Source compilers: no portals left to hand out: help the threads still working
	if (s_flowTotal)
	{
		FlowAtomicAdd (&s_flowDone, 1);
		if (s_flowStarted >= s_flowTotal)
			HelpWithFlows (iThread, NULL);
	}
}


/*
===============================================================================

This is a rough first-order aproximation that is used to trivially reject some
of the final calculations.


Calculates portalfront and portalflood bit vectors

===============================================================================
*/

int		c_flood, c_vis;

/*
==================
SimpleFlood

==================
*/
void SimpleFlood (portal_t *srcportal, int leafnum)
{
	int		i;
	leaf_t	*leaf;
	portal_t	*p;
	int		pnum;

	leaf = &leafs[leafnum];
	
	for (i=0 ; i<leaf->portals.Count(); i++)
	{
		p = leaf->portals[i];
		pnum = p - portals;
		if ( !CheckBit( srcportal->portalfront, pnum ) )
			continue;

		if ( CheckBit( srcportal->portalflood, pnum ) )
			continue;

		SetBit( srcportal->portalflood, pnum );
		
		SimpleFlood (srcportal, p->leaf);
	}
}

/*
==============
BasePortalVis
==============
*/
void BasePortalVis (int iThread, int portalnum)
{
	int			j, k;
	portal_t	*tp, *p;
	float		d;
	winding_t	*w;
	Vector		segment;
	double		dist2, minDist2;

	// get the portal
	p = portals+portalnum;

	//
	// allocate memory for bitwise vis solutions for this portal
	//
	p->portalfront = (byte*)malloc (portalbytes);
	memset (p->portalfront, 0, portalbytes);

	p->portalflood = (byte*)malloc (portalbytes);
	memset (p->portalflood, 0, portalbytes);
	
	p->portalvis = (byte*)malloc (portalbytes);
	memset (p->portalvis, 0, portalbytes);
	
	//
	// test the given portal against all of the portals in the map
	//
	for (j=0, tp = portals ; j<g_numportals*2 ; j++, tp++)
	{
		// don't test against itself
		if (j == portalnum)
			continue;

		//
		//
		//
		w = tp->winding;
		for (k=0 ; k<w->numpoints ; k++)
		{
			d = DotProduct (w->points[k], p->plane.normal) - p->plane.dist;
			if (d > ON_VIS_EPSILON)
				break;
		}
		if (k == w->numpoints)
			continue;	// no points on front

		//
		//
		//
		w = p->winding;
		for (k=0 ; k<w->numpoints ; k++)
		{
			d = DotProduct (w->points[k], tp->plane.normal) - tp->plane.dist;
			if (d < -ON_VIS_EPSILON)
				break;
		}
		if (k == w->numpoints)
			continue;	// no points on front

		//
		// if using radius visibility -- check to see if any portal points lie inside of the
		// radius given
		//
		if( g_bUseRadius )
		{
			w = tp->winding;
			minDist2 = 1024000000.0;			// 32000^2
			for( k = 0; k < w->numpoints; k++ )
			{
				VectorSubtract( w->points[k], p->origin, segment );
				dist2 = ( segment[0] * segment[0] ) + ( segment[1] * segment[1] ) + ( segment[2] * segment[2] );
				if( dist2 < minDist2 )
				{
					minDist2 = dist2;
				}
			}

			if( minDist2 > g_VisRadius )
				continue;
		}

		// add current portal to given portal's list of visible portals
		SetBit( p->portalfront, j );
	}
	
	SimpleFlood (p, p->leaf);

	p->nummightsee = CountBits (p->portalflood, g_numportals*2);
//	Msg ("portal %i: %i mightsee\n", portalnum, p->nummightsee);
	c_flood += p->nummightsee;
}





/*
===============================================================================

This is a second order aproximation 

Calculates portalvis bit vector

WAAAAAAY too slow.

===============================================================================
*/

/*
==================
RecursiveLeafBitFlow

==================
*/
void RecursiveLeafBitFlow (int leafnum, byte *mightsee, byte *cansee)
{
	portal_t	*p;
	leaf_t 		*leaf;
	int			i, j;
	long		more;
	int			pnum;
	byte		newmight[MAX_PORTALS/8];

	leaf = &leafs[leafnum];
	
// check all portals for flowing into other leafs	
	for (i=0 ; i<leaf->portals.Count(); i++)
	{
		p = leaf->portals[i];
		pnum = p - portals;

		// if some previous portal can't see it, skip
		if ( !CheckBit( mightsee, pnum ) )
			continue;

		// if this portal can see some portals we mightsee, recurse
		more = 0;
		for (j=0 ; j<portallongs ; j++)
		{
			((long *)newmight)[j] = ((long *)mightsee)[j] 
				& ((long *)p->portalflood)[j];
			more |= ((long *)newmight)[j] & ~((long *)cansee)[j];
		}

		if (!more)
			continue;	// can't see anything new

		SetBit( cansee, pnum );

		RecursiveLeafBitFlow (p->leaf, newmight, cansee);
	}	
}

/*
==============
BetterPortalVis
==============
*/
void BetterPortalVis (int portalnum)
{
	portal_t	*p;

	p = portals+portalnum;

	RecursiveLeafBitFlow (p->leaf, p->portalflood, p->portalvis);

	// build leaf vis information
	p->nummightsee = CountBits (p->portalvis, g_numportals*2);
	c_vis += p->nummightsee;
}


