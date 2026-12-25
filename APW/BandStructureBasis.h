#pragma once

#include <vector>

#include "Vector3D.h"

#include "SymmetryPoints.h"
#include "Pseudopotential.h"
#include "Numerov.h"


namespace APW
{

class BandStructureBasis
{
public:
	// pass rmax as you want it or negative to have it computed as for touching spheres
	// a for Cu: 6.8219117
	// a for Al: 4.046 / 0.529177210544 (conversion from Angstroms to Bohrs)
	// for Al the muffin should be smaller, not touching as in Cu case. A 0.39 multiplication seems ok.
	// a for Au: 4.065 / 0.529177210544
	BandStructureBasis(double a = 6.8219117 /*4.046 / 0.529177210544*/, double rmax = -1. /*sqrt(2.) * 4.046 / 0.529177210544 / 4. * 0.39*/); // commented out, some 'experimental' values for Al

	// The two-argument constructor uses Cu. For Al also pass the loaded al.lda.lps table.
	BandStructureBasis(double a, double rmax, const Pseudopotential& potential);

	SymmetryPoints symmetryPoints;
	std::vector<unsigned int> symmetryPointsPositions;

	virtual void Initialize(std::vector<std::string> path, unsigned int nrPoints = 600, unsigned int nearestNeighborsNumber = 10);

	unsigned int GetPointsNumber() const { return static_cast<unsigned int>(kpoints.size()); }

	unsigned int GetAtomicNumber() const { return m_pseudopotential.IsValid() ? m_pseudopotential.GetZ() : 29U; }

	const std::vector<std::string>& GetPath() const { return m_path; }

protected:
	std::vector<std::string> m_path;
	std::vector<Vector3D<double>> basisVectors;
	std::vector<Vector3D<double>> kpoints;
	double m_a;
	double m_Rmax;

	bool GenerateBasisVectors(unsigned int nearestNeighborsNumber);

	void InitializePotential(Potential& potential, int numerovGridNodes, double Rp, double deltaGrid) const
	{
		potential.m_potentialValues.resize(numerovGridNodes);
		for (int i = 0; i < numerovGridNodes; ++i)
		{
			const double r = Rp * (exp(i * deltaGrid) - 1.);
			// A tabulated potential already contains V(r). The outward
			// integration starts at i = 1, so skip the Cu singularity at zero.
			potential.m_potentialValues[i] = m_pseudopotential.IsValid()
				? m_pseudopotential.Value(r) : (i == 0 ? 0. : -Pseudopotential::VeffCu(r) / r);
		}
	}

private:
	Pseudopotential m_pseudopotential;
};

}

