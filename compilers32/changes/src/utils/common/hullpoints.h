//========= Old Source compilers =============================================//
//
// Purpose: which points of a mesh its convex hull is made of.
//
// vbsp gives the physics library every vertex of every static prop model's mesh to make a
// convex hull of (which leaves a prop touches is worked out with it), and vrad does the same
// for models without a collision model. The library is very slow at that: 0.4 seconds for a hull
// of 200 points, 20 seconds for one of 670. So the hull is made here (points inside of it don't
// matter), and the library, where it is needed, gets it in pieces of a few points: a convex
// shape is the sum of the convex pieces between parts of its surface and a point in its middle.
//
//=============================================================================//

#ifndef HULLPOINTS_H
#define HULLPOINTS_H
#ifdef _WIN32
#pragma once
#endif

#include "mathlib/vector.h"
#include "tier1/utlvector.h"

class CHullPoints
{
public:
	// Leaves only the points the convex hull needs in the list (their order stays) and returns
	// how many there are. When a hull can't be made (a flat mesh), only double points go.
	static int Reduce( Vector **ppVerts, int nVerts )
	{
		nVerts = RemoveDoubles( ppVerts, nVerts );
		if ( nVerts <= 16 )
			return nVerts;
		CHullPoints hull( ppVerts, nVerts );
		if ( !hull.Build() )
			return nVerts;
		int nOut = 0;
		for ( int i = 0; i < nVerts; i++ )
		{
			if ( hull.m_Used[i] )
				ppVerts[nOut++] = ppVerts[i];
		}
		return nOut;
	}

	// The triangles of the convex hull, three points each, counter-clockwise seen from outside.
	// false: it can't be made (a flat mesh).
	static bool Triangles( Vector **ppVerts, int nVerts, CUtlVector<Vector> &tris )
	{
		nVerts = RemoveDoubles( ppVerts, nVerts );
		CHullPoints hull( ppVerts, nVerts );
		if ( nVerts < 4 || !hull.Build() )
			return false;
		for ( int f = 0; f < hull.m_Faces.Count(); f++ )
		{
			for ( int i = 0; i < 3 && !hull.m_Faces[f].gone; i++ )
				tris.AddToTail( *ppVerts[hull.m_Faces[f].v[i]] );
		}
		return true;
	}

	// The convex hull in convex pieces that together are exactly it: points has the points of one
	// piece after the other, counts how many each has. A hull of at most nMaxPoints is one piece.
	static void Pieces( Vector **ppVerts, int nVerts, int nMaxPoints, CUtlVector<Vector> &points, CUtlVector<int> &counts )
	{
		nVerts = RemoveDoubles( ppVerts, nVerts );
		CHullPoints hull( ppVerts, nVerts );
		bool bMade = nVerts > nMaxPoints && hull.Build();
		int nUsed = 0;
		Vector middle( 0, 0, 0 );
		for ( int i = 0; i < nVerts; i++ )
		{
			if ( !bMade || hull.m_Used[i] )
			{
				nUsed++;
				middle += *ppVerts[i];
			}
		}
		middle *= 1.0f / max( nUsed, 1 );
		if ( !bMade || nUsed <= nMaxPoints )
		{
			for ( int i = 0; i < nVerts; i++ )
			{
				if ( !bMade || hull.m_Used[i] )
					points.AddToTail( *ppVerts[i] );
			}
			counts.AddToTail( nUsed );
			return;
		}
		// parts of the surface that hang together, each with the point in the middle
		CUtlVector<int> have;		// the piece a point was last added to
		have.SetCount( nVerts );
		for ( int i = 0; i < nVerts; i++ )
			have[i] = -1;
		for ( int f = 0; f < hull.m_Faces.Count(); f++ )
			hull.m_Faces[f].mark = hull.m_Faces[f].gone ? 1 : 0;	// 1: done
		CUtlVector<int> todo;
		for ( int f = 0; f < hull.m_Faces.Count(); f++ )
		{
			if ( hull.m_Faces[f].mark )
				continue;
			int nPiece = counts.Count(), nPoints = 1;
			points.AddToTail( middle );
			todo.RemoveAll();
			todo.AddToTail( f );
			for ( int t = 0; t < todo.Count(); t++ )
			{
				face_t &face = hull.m_Faces[todo[t]];
				if ( face.mark )
					continue;
				int nNew = 0;
				for ( int i = 0; i < 3; i++ )
					nNew += have[face.v[i]] != nPiece;
				if ( nPoints + nNew > nMaxPoints )
					continue;		// (it starts or joins a later piece)
				face.mark = 1;
				for ( int i = 0; i < 3; i++ )
				{
					if ( have[face.v[i]] != nPiece )
					{
						have[face.v[i]] = nPiece;
						points.AddToTail( *ppVerts[face.v[i]] );
						nPoints++;
					}
					todo.AddToTail( face.next[i] );
				}
			}
			counts.AddToTail( nPoints );
		}
	}

private:
	struct point_t { double x, y, z; };
	struct face_t
	{
		int		v[3];		// counter-clockwise seen from outside
		int		next[3];	// the face on the other side of the edge v[i], v[i+1]
		double	nx, ny, nz, d;
		bool	gone;
		int		mark;
	};

	// how far outside of the hull a point may stay (units); the check at the end allows twice that
	static double Tolerance() { return 0.001; }

	CHullPoints( Vector **ppVerts, int nVerts ) : m_nMark( 0 )
	{
		m_Points.SetSize( nVerts );
		m_Used.SetSize( nVerts );
		for ( int i = 0; i < nVerts; i++ )
		{
			m_Points[i].x = ppVerts[i]->x;
			m_Points[i].y = ppVerts[i]->y;
			m_Points[i].z = ppVerts[i]->z;
			m_Used[i] = false;
		}
	}

	static int ComparePoints( const void *a, const void *b )
	{
		const Vector *p = *(const Vector * const *)a, *q = *(const Vector * const *)b;
		for ( int i = 0; i < 3; i++ )
		{
			if ( (*p)[i] != (*q)[i] )
				return (*p)[i] < (*q)[i] ? -1 : 1;
		}
		return p < q ? -1 : p > q ? 1 : 0;	// (the first of the same ones in the mesh first)
	}

	static int CompareAddresses( const void *a, const void *b )
	{
		const Vector *p = *(const Vector * const *)a, *q = *(const Vector * const *)b;
		return p < q ? -1 : p > q ? 1 : 0;
	}

	static int RemoveDoubles( Vector **ppVerts, int nVerts )
	{
		if ( nVerts < 2 )
			return nVerts;
		qsort( ppVerts, nVerts, sizeof( Vector * ), ComparePoints );
		int nOut = 1;
		for ( int i = 1; i < nVerts; i++ )
		{
			const Vector &p = *ppVerts[i], &q = *ppVerts[nOut - 1];
			if ( p.x != q.x || p.y != q.y || p.z != q.z )
				ppVerts[nOut++] = ppVerts[i];
		}
		qsort( ppVerts, nOut, sizeof( Vector * ), CompareAddresses );	// (the mesh's order again)
		return nOut;
	}

	double Distance( const face_t &f, int p ) const
	{
		const point_t &q = m_Points[p];
		return f.nx * q.x + f.ny * q.y + f.nz * q.z - f.d;
	}

	bool SetPlane( face_t &f ) const
	{
		const point_t &a = m_Points[f.v[0]], &b = m_Points[f.v[1]], &c = m_Points[f.v[2]];
		double ux = b.x - a.x, uy = b.y - a.y, uz = b.z - a.z;
		double vx = c.x - a.x, vy = c.y - a.y, vz = c.z - a.z;
		double nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
		double len = sqrt( nx * nx + ny * ny + nz * nz );
		if ( len < 1e-9 )
			return false;
		f.nx = nx / len;
		f.ny = ny / len;
		f.nz = nz / len;
		f.d = f.nx * a.x + f.ny * a.y + f.nz * a.z;
		return true;
	}

	int AddFace( int a, int b, int c )
	{
		face_t f;
		f.v[0] = a;
		f.v[1] = b;
		f.v[2] = c;
		f.next[0] = f.next[1] = f.next[2] = -1;
		f.gone = false;
		f.mark = 0;
		if ( !SetPlane( f ) )
			return -1;
		return m_Faces.AddToTail( f );
	}

	// four points that aren't in one plane, as far apart as can be found easily
	bool Start()
	{
		int n = m_Points.Count();
		int a = 0, b = 0;
		double best = 0;
		for ( int axis = 0; axis < 3; axis++ )
		{
			int lo = 0, hi = 0;
			for ( int i = 1; i < n; i++ )
			{
				if ( ( &m_Points[i].x )[axis] < ( &m_Points[lo].x )[axis] ) lo = i;
				if ( ( &m_Points[i].x )[axis] > ( &m_Points[hi].x )[axis] ) hi = i;
			}
			double size = ( &m_Points[hi].x )[axis] - ( &m_Points[lo].x )[axis];
			if ( size > best )
			{
				best = size;
				a = lo;
				b = hi;
			}
		}
		if ( best < 0.1 )
			return false;
		const point_t &p = m_Points[a], &q = m_Points[b];
		double ux = q.x - p.x, uy = q.y - p.y, uz = q.z - p.z;
		int c = -1;
		best = 0.01;	// (twice the area, squared)
		for ( int i = 0; i < n; i++ )
		{
			double vx = m_Points[i].x - p.x, vy = m_Points[i].y - p.y, vz = m_Points[i].z - p.z;
			double nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
			double area = nx * nx + ny * ny + nz * nz;
			if ( area > best )
			{
				best = area;
				c = i;
			}
		}
		if ( c < 0 )
			return false;
		face_t f;
		f.v[0] = a;
		f.v[1] = b;
		f.v[2] = c;
		if ( !SetPlane( f ) )
			return false;
		int d = -1;
		best = 0.05;
		double side = 0;
		for ( int i = 0; i < n; i++ )
		{
			double dist = Distance( f, i );
			if ( fabs( dist ) > best )
			{
				best = fabs( dist );
				side = dist;
				d = i;
			}
		}
		if ( d < 0 )
			return false;	// flat
		if ( side > 0 )
		{
			int t = b;
			b = c;
			c = t;
		}
		// d is behind a, b, c now
		int f0 = AddFace( a, b, c ), f1 = AddFace( a, d, b ), f2 = AddFace( b, d, c ), f3 = AddFace( c, d, a );
		if ( f0 < 0 || f1 < 0 || f2 < 0 || f3 < 0 )
			return false;
		SetNext( f0, f1, f2, f3 );
		SetNext( f1, f3, f2, f0 );
		SetNext( f2, f1, f3, f0 );
		SetNext( f3, f2, f1, f0 );
		m_Used[a] = m_Used[b] = m_Used[c] = m_Used[d] = true;
		return true;
	}

	void SetNext( int f, int a, int b, int c )
	{
		m_Faces[f].next[0] = a;
		m_Faces[f].next[1] = b;
		m_Faces[f].next[2] = c;
	}

	// the hull grows to a point that is outside of face f
	bool AddPoint( int p, int f )
	{
		// the faces that see it, connected to f
		m_nMark++;
		m_Seen.RemoveAll();
		m_Seen.AddToTail( f );
		m_Faces[f].mark = m_nMark;
		m_Edges.RemoveAll();
		for ( int i = 0; i < m_Seen.Count(); i++ )
		{
			for ( int e = 0; e < 3; e++ )
			{
				int g = m_Faces[m_Seen[i]].next[e];
				if ( m_Faces[g].mark == m_nMark )
					continue;
				if ( Distance( m_Faces[g], p ) > 1e-9 )
				{
					m_Faces[g].mark = m_nMark;
					m_Seen.AddToTail( g );
				}
			}
		}
		// the edges around them, each with the face on its other side
		for ( int i = 0; i < m_Seen.Count(); i++ )
		{
			const face_t &s = m_Faces[m_Seen[i]];
			for ( int e = 0; e < 3; e++ )
			{
				if ( m_Faces[s.next[e]].mark != m_nMark )
				{
					edge_t edge;
					edge.a = s.v[e];
					edge.b = s.v[( e + 1 ) % 3];
					edge.other = s.next[e];
					edge.face = -1;
					m_Edges.AddToTail( edge );
				}
			}
		}
		if ( m_Edges.Count() < 3 )
			return false;
		for ( int i = 0; i < m_Seen.Count(); i++ )
			m_Faces[m_Seen[i]].gone = true;
		// a face from each of them to the point
		for ( int i = 0; i < m_Edges.Count(); i++ )
		{
			edge_t &edge = m_Edges[i];
			edge.face = AddFace( edge.a, edge.b, p );
			if ( edge.face < 0 )
				return false;
			m_Faces[edge.face].next[0] = edge.other;
			face_t &o = m_Faces[edge.other];
			int e = 0;
			while ( e < 3 && !( o.v[e] == edge.b && o.v[( e + 1 ) % 3] == edge.a ) )
				e++;
			if ( e == 3 )
				return false;
			o.next[e] = edge.face;
		}
		for ( int i = 0; i < m_Edges.Count(); i++ )
		{
			int nAfter = -1, nBefore = -1;
			for ( int k = 0; k < m_Edges.Count(); k++ )
			{
				if ( m_Edges[k].a == m_Edges[i].b )
				{
					if ( nAfter >= 0 )
						return false;	// not one simple loop
					nAfter = m_Edges[k].face;
				}
				if ( m_Edges[k].b == m_Edges[i].a )
				{
					if ( nBefore >= 0 )
						return false;
					nBefore = m_Edges[k].face;
				}
			}
			if ( nAfter < 0 || nBefore < 0 )
				return false;
			m_Faces[m_Edges[i].face].next[1] = nAfter;
			m_Faces[m_Edges[i].face].next[2] = nBefore;
		}
		m_Used[p] = true;
		return true;
	}

	bool Build()
	{
		if ( !Start() )
			return false;
		// the point furthest outside of each face, until none is outside any more; a point that
		// is inside of all faces is never looked at again
		CUtlVector<int> left;
		for ( int i = 0; i < m_Points.Count(); i++ )
		{
			if ( !m_Used[i] )
				left.AddToTail( i );
		}
		int nDone = 0;		// the faces before this one have nothing outside
		while ( nDone < m_Faces.Count() )
		{
			if ( m_Faces[nDone].gone )
			{
				nDone++;
				continue;
			}
			int nBest = -1;
			double best = Tolerance();
			for ( int i = 0; i < left.Count(); i++ )
			{
				double d = Distance( m_Faces[nDone], left[i] );
				if ( d > best )
				{
					best = d;
					nBest = left[i];
				}
			}
			if ( nBest < 0 )
			{
				nDone++;
				continue;
			}
			if ( !AddPoint( nBest, nDone ) )
				return false;
			if ( m_Faces.Count() > 200000 )
				return false;
			// now and then: leave out what is inside for good
			if ( ( m_nMark & ( m_nMark - 1 ) ) == 0 || m_nMark % 256 == 0 )
				DropInside( left );
		}
		// the check: no point is outside of any face, the ones the hull is made of included
		for ( int f = 0; f < m_Faces.Count(); f++ )
		{
			if ( m_Faces[f].gone )
				continue;
			for ( int i = 0; i < m_Points.Count(); i++ )
			{
				if ( Distance( m_Faces[f], i ) > 2 * Tolerance() )
					return false;
			}
		}
		// points only faces that are gone used are inside
		for ( int i = 0; i < m_Used.Count(); i++ )
			m_Used[i] = false;
		for ( int f = 0; f < m_Faces.Count(); f++ )
		{
			if ( !m_Faces[f].gone )
				m_Used[m_Faces[f].v[0]] = m_Used[m_Faces[f].v[1]] = m_Used[m_Faces[f].v[2]] = true;
		}
		return true;
	}

	void DropInside( CUtlVector<int> &left ) const
	{
		int nOut = 0;
		for ( int i = 0; i < left.Count(); i++ )
		{
			bool inside = true;
			for ( int f = 0; f < m_Faces.Count() && inside; f++ )
			{
				if ( !m_Faces[f].gone && Distance( m_Faces[f], left[i] ) > 0 )
					inside = false;
			}
			if ( !inside )
				left[nOut++] = left[i];
		}
		left.SetCountNonDestructively( nOut );
	}

	struct edge_t { int a, b, other, face; };

	CUtlVector<point_t>	m_Points;
	CUtlVector<bool>	m_Used;
	CUtlVector<face_t>	m_Faces;
	CUtlVector<int>		m_Seen;
	CUtlVector<edge_t>	m_Edges;
	int					m_nMark;
};

#endif // HULLPOINTS_H
