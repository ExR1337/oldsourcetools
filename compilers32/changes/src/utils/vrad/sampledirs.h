//========= Old Source compilers =============================================//
//
// Purpose: the directions of DirectionalSampler_t (halton.h), worked out once.
//
// Valve's vrad starts a new sampler for every sample it lights with the sky (up to 2592
// directions with -final) and for every vertex and leaf that gathers bounced light, and works
// out the same directions again each time: two Halton numbers, an arc cosine, three sines and
// cosines. They are always the same, so they are kept in a table: the same numbers, only read.
//
//=============================================================================//

#ifndef SAMPLEDIRS_H
#define SAMPLEDIRS_H
#ifdef _WIN32
#pragma once
#endif

#include "mathlib/halton.h"

#define NUM_KEPT_DIRECTIONS		8192

extern Vector g_KeptDirections[NUM_KEPT_DIRECTIONS];

class SampleDirections_t
{
public:
	SampleDirections_t() : m_nNext( 0 ), m_pSampler( NULL ) {}
	~SampleDirections_t() { delete m_pSampler; }

	Vector NextValue()
	{
		if ( m_nNext < NUM_KEPT_DIRECTIONS )
			return g_KeptDirections[m_nNext++];
		return Later();
	}

private:
	Vector Later();		// after the table's end

	int						m_nNext;
	DirectionalSampler_t	*m_pSampler;

	SampleDirections_t( const SampleDirections_t & );
	void operator=( const SampleDirections_t & );
};

#endif // SAMPLEDIRS_H
