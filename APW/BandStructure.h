#pragma once

#include <vector>
#include <atomic>

#include "Vector3D.h"

#include "Options.h"

#include "BandStructureBasis.h"


namespace APW
{

	class BandStructure : public BandStructureBasis
	{
	public:
		// pass rmax as you want it or negative to have it computed as for touching spheres
		// a for Cu: 6.8219117
		// a for Al: 4.046 / 0.529177210544 (conversion from Angstroms to Bohrs)
		// for Al the muffin should be smaller, not touching as in Cu case. A 0.39 multiplication seems ok.
		// a for Au: 4.065 / 0.529177210544
		BandStructure(double a = 6.8219117 /*4.046 / 0.529177210544*/, double rmax = -1. /*sqrt(2.) * 4.046 / 0.529177210544 / 4. * 0.39*/) // commented out, some 'experimental' values for Al
			: BandStructureBasis(a, rmax)
		{
		};

		// For Al pass the geometry above and the loaded al.lda.lps table.
		BandStructure(double a, double rmax, const APW::Pseudopotential& potential)
			: APW::BandStructureBasis(a, rmax, potential)
		{
		}

		std::vector<std::vector<double>> results;

		void Initialize(std::vector<std::string> path, unsigned int nrPoints = 600, unsigned int nearestNeighborsNumber = 10) override
		{
			BandStructureBasis::Initialize(path, nrPoints, nearestNeighborsNumber);
			results.clear();
			results.reserve(nrPoints);
		};

		std::vector<std::vector<double>> Compute(const std::atomic_bool& terminate, const Options& options);
	};

}

