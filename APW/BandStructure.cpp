#include "BandStructure.h"
#include "Hamiltonian.h"
#include "Numerov.h"

#include <algorithm>
#include <cmath>
#include <future>
#include <utility>

namespace APW
{
	namespace
	{
		constexpr double minE = -0.2, maxE = 0.8;
		constexpr double energyTolerance = 1E-9;
		constexpr int numerovIntervals = 2000;
		constexpr double deltaGrid = 0.005;
		constexpr int lMax = 8;
		using Solver = Numerov<NumerovFunctionNonUniformGrid>;

		struct Sample
		{
			double energy;
			std::vector<double> ratios;
		};

		Sample Evaluate(Solver& numerov, double energy)
		{
			Sample sample{energy, std::vector<double>(lMax + 1)};
			for (int l = 0; l <= lMax; ++l)
				sample.ratios[l] = numerov.SolveSchrodinger(numerovIntervals, l, energy, numerovIntervals);
			return sample;
		}

		using Interval = std::pair<Sample, Sample>;

		// Between poles u'(R)/u(R) decreases with energy. A jump upwards
		// brackets a zero of u(R), where the secular matrix is singular.
		// Keep the two sides separate, refining only that small gap.
		void ExtendIntervals(std::vector<Interval>& intervals, Solver& numerov, const Sample& right)
		{
			auto& left = intervals.back().second;
			for (int l = 0; l <= lMax; ++l)
			{
				if (std::isfinite(left.ratios[l]) && std::isfinite(right.ratios[l])
					&& right.ratios[l] <= left.ratios[l])
					continue;

				if (right.energy - left.energy <= energyTolerance)
					intervals.emplace_back(right, right);
				else
				{
					const auto mid = Evaluate(numerov, 0.5 * (left.energy + right.energy));
					ExtendIntervals(intervals, numerov, mid);
					ExtendIntervals(intervals, numerov, right);
				}
				return;
			}
			left = right;
		}

		int Count(Secular& secular, const Sample& sample)
		{
			secular.ComputeHamiltonian(sample.energy, sample.ratios);
			return secular.NegativeEigenvalues();
		}

		// On each continuous interval H(E) decreases with E. A change of n
		// in its negative eigenvalue count gives n bands, even when two
		// roots coincide or are too close to change the sampled det(H) sign.
		void FindBands(Secular& secular, Solver& numerov, double low, double high,
			int countLow, int countHigh, std::vector<double>& bands, const std::atomic_bool& terminate)
		{
			if (terminate || countHigh <= countLow) return;

			const double mid = 0.5 * (low + high);
			if (high - low <= energyTolerance)
			{
				bands.insert(bands.end(), countHigh - countLow, mid);
				return;
			}

			const int countMid = Count(secular, Evaluate(numerov, mid));
			FindBands(secular, numerov, low, mid, countLow, countMid, bands, terminate);
			FindBands(secular, numerov, mid, high, countMid, countHigh, bands, terminate);
		}
	}

	std::vector<std::vector<double>> BandStructure::Compute(const std::atomic_bool& terminate, const Options& options)
	{
		std::vector<std::vector<double>> res(kpoints.size());
		if (terminate || kpoints.empty()) return res;

		const double Rp = m_Rmax / (exp(numerovIntervals * deltaGrid) - 1.);
		Potential potential;
		InitializePotential(potential, numerovIntervals + 1, Rp, deltaGrid);

		// The radial equation is independent of k. Use the original 0.001 Ha
		// mesh to locate the poles once, then refine the roots for each k.
		Solver radial(potential, deltaGrid, m_Rmax, numerovIntervals + 1);
		const auto first = Evaluate(radial, minE);
		std::vector<Interval> intervals{{first, first}};
		constexpr int steps = 1000;
		for (int i = 1; i <= steps && !terminate; ++i)
			ExtendIntervals(intervals, radial, Evaluate(radial, minE + i * (maxE - minE) / steps));

		const size_t threads = std::min(kpoints.size(), static_cast<size_t>(std::max(1, options.nrThreads)));
		std::vector<std::future<void>> tasks;
		for (size_t t = 0; t < threads && !terminate; ++t)
		{
			tasks.push_back(std::async(threads == 1 ? std::launch::deferred : std::launch::async, [&, t]()
			{
				Secular secular(basisVectors, m_Rmax, m_a * m_a * m_a / 4., lMax);
				Solver numerov(potential, deltaGrid, m_Rmax, numerovIntervals + 1);
				const size_t end = (t + 1) * kpoints.size() / threads;
				for (size_t k = t * kpoints.size() / threads; k < end && !terminate; ++k)
				{
					secular.ComputeBC(kpoints[k]);
					for (const auto& [left, right] : intervals)
					{
						if (left.energy == right.energy) continue;
						const int startCount = Count(secular, left);
						const int endCount = Count(secular, right);
						FindBands(secular, numerov, left.energy, right.energy, startCount, endCount, res[k], terminate);
					}
				}
			}));
		}
		for (auto& task : tasks) task.get();
		return res;
	}
}
