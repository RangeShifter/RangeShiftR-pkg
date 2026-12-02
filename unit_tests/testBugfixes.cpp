#ifdef UNIT_TESTS

// Regression tests for issues found in the code review of October 2026.
// Each test documents the expected (correct) behaviour. On the unfixed code
// base the tests either fail an assertion or trigger an AddressSanitizer /
// UndefinedBehaviourSanitizer report (build with -fsanitize=address,undefined).
//
// Tests are registered in a map so that they can be run all at once
// (testBugfixes(), called from Main.cpp) or individually
// (runBugfixTest("name"), useful to demonstrate one failure at a time).

#include <numeric>
#include <functional>
#include <map>
#include <string>
#include <cmath>

#include "../Individual.h"
#include "../Population.h"
#include "../Community.h"
#include "../SubCommunity.h"
#include "../FractalGenerator.h"
#include "../Management.h"

using namespace std;

namespace {

	// ---------------------------------------------------------------------
	// helpers
	// ---------------------------------------------------------------------

	// Kernel-dispersing, non-structured asexual species with one suitable
	// habitat (index 0, K = 100) and one unsuitable habitat (index 1, K = 0)
	void setUpKernelSpecies(Species& sp, float meanDist, bool wait, bool go2nbr) {
		sp.createHabK(2);
		sp.setHabK(0, 100.0);
		sp.setHabK(1, 0.0);
		demogrParams d = createDefaultHaploidDemogrParams();
		sp.setDemogr(d);
		transferRules trfr;
		trfr.usesMovtProc = false;
		trfr.indVar = trfr.sexDep = trfr.stgDep = false;
		trfr.twinKern = trfr.distMort = trfr.habMort = trfr.costMap = false;
		trfr.moveType = 0; // not used for kernels (1 = SMS, 2 = CRW)
		sp.setTrfrRules(trfr);
		sp.setFullKernel(false);
		trfrMortParams mort;
		mort.fixedMort = 0.0; mort.mortAlpha = 0.0; mort.mortBeta = 1.0;
		sp.setMortParams(mort);
		settleType st; st.stgDep = st.sexDep = st.indVar = false;
		sp.setSettle(st);
		settleRules sr;
		sr.densDep = false; sr.findMate = false;
		sr.wait = wait; sr.go2nbrLocn = go2nbr;
		sp.setSettRules(0, 0, sr);
		trfrKernelParams kern;
		kern.meanDist1 = meanDist; kern.meanDist2 = meanDist; kern.probKern1 = 1.0;
		sp.overrideKernels(0, 0, kern);
	}

	landParams makeLandParams(int dimX, int dimY) {
		landParams lp = createDefaultLandParams(dimX);
		lp.dimX = dimX; lp.dimY = dimY;
		lp.maxX = dimX - 1; lp.maxY = dimY - 1;
		return lp;
	}

	// ---------------------------------------------------------------------
	// RSrandom
	// ---------------------------------------------------------------------

	// getRNG() must hand out the generator itself, not a copy: otherwise
	// two consecutive shuffles (or samples) reuse the same random stream.
	void test_getRNG_advances_state() {
		RSrandom rsr;
		vector<int> a(50), b(50);
		iota(a.begin(), a.end(), 0);
		iota(b.begin(), b.end(), 0);
		shuffle(a.begin(), a.end(), rsr.getRNG());
		shuffle(b.begin(), b.end(), rsr.getRNG());
		assert(a != b); // P(equal | correct RNG) = 1/50!
	}

	// ---------------------------------------------------------------------
	// Species
	// ---------------------------------------------------------------------

	// The ploidy flag must be set by the constructor, not only by setDemogr()
	void test_species_diploid_initialised() {
		Species asexual(0);
		assert(!asexual.isDiploid());
		Species sexual(1);
		assert(sexual.isDiploid());
	}

	// 10 stages x 2 sexes = 20 is a valid (maximal) weights matrix dimension
	void test_ddweights_maximal_dimension() {
		Species sp;
		const short dim = gMaxNbStages * gMaxNbSexes;
		sp.createDDwtFec(dim);
		sp.setDDwtFec(dim - 1, dim - 1, 0.5f);
		assert(sp.getDDwtFec(dim - 1, dim - 1) == 0.5f);
	}

	// Requesting a trait that was never added must not dereference end()
	void test_getSpTrait_missing_trait_throws() {
		Species sp;
		bool thrown = false;
		try { sp.getSpTrait(NEUTRAL); }
		catch (const exception&) { thrown = true; }
		assert(thrown);
	}

	// ---------------------------------------------------------------------
	// Parameters
	// ---------------------------------------------------------------------

	// saveVisits (SMS heat map) must survive a setSim()/getSim() round trip
	// also outside of the R package
	void test_paramSim_roundtrip_saveVisits() {
		paramSim p;
		simParams s = p.getSim();
		s.saveVisits = true;
		s.batchNum = 0; s.simulation = 0; s.reps = 1; s.years = 1;
		p.setSim(s);
		assert(p.getSim().saveVisits == true);
	}

	// ---------------------------------------------------------------------
	// Cell / Patch
	// ---------------------------------------------------------------------

	// An invalid landscape-change index must not write out of bounds
	void test_cell_changeHabIndex_out_of_range() {
		Cell c(0, 0, (Patch*)nullptr, 1);
		c.changeHabIndex(5, 2); // only index 0 exists
		assert(c.getHabIndex(0) == 1);
	}

	// Cells without a demographic scaling vector for the current landscape
	// must not be read out of bounds
	void test_patch_demoscaling_missing_layer() {
		Patch p(1, 1);
		Cell* c = new Cell(0, 0, &p, 0);
		p.addCell(c, 0, 0);
		patchLimits lim; lim.xMin = lim.yMin = 0; lim.xMax = lim.yMax = 10;
		p.setPatchDemoScaling(0, lim); // the cell has no scaling layers at all
		vector<float> ds = p.getDemoScaling();
		assert((int)ds.size() == nDSlayer);
		for (float v : ds) assert(v >= 0.0f && v <= 1.0f);
		delete c;
	}

	// ---------------------------------------------------------------------
	// Population
	// ---------------------------------------------------------------------

	// Translocation filter: max_age must remove individuals OLDER than max_age
	void test_translocation_max_age_filter() {
		Landscape* pLandscape = new Landscape;
		Patch* pPatch = pLandscape->newPatch(1);
		Cell* pCell = new Cell(0, 0, pPatch, 0);
		pPatch->addCell(pCell, 0, 0);
		Species* pSpecies = createDefaultSpecies();
		pSpecies->setDemogr(createDefaultHaploidDemogrParams());
		Population pop(pSpecies, pPatch, 0, 1);
		for (short age = 1; age <= 5; age++)
			pop.recruit(new Individual(pSpecies, pCell, pPatch, 1, age, 0, 0.0, false, 1));

		vector<Individual*> selected = pop.getIndsWithCharacteristics(-9, 3, -9, -9);
		assert(selected.size() == 3);
		for (Individual* ind : selected) assert(ind->getStats().age <= 3);
	}

	// Offspring of an asexual (female-only) species must all be female,
	// even if a proportion of males has been set
	void test_asexual_offspring_are_female() {
		Landscape* pLandscape = new Landscape;
		Patch* pPatch = pLandscape->newPatch(1);
		Cell* pCell = new Cell(0, 0, pPatch, 0);
		pPatch->addCell(pCell, 0, 0);
		Species* pSpecies = createDefaultSpecies();
		demogrParams d = createDefaultHaploidDemogrParams();
		d.propMales = 0.5; // e.g. left over from a sexual parameterisation
		pSpecies->setDemogr(d);
		Population pop(pSpecies, pPatch, 200, 1);
		vector<float> scaling(nDSlayer, 1.0f);
		pop.reproduction(100000.0f, 1.0f, 1, scaling);
		pop.fledge();
		assert(pop.getNbInds() > 0);
		for (Individual* ind : pop.getIndividualsInStage(0))
			assert(ind->getSex() == FEM);
		assert(pop.getNbInds(0, 1) == 0); // no males counted
	}

	// ---------------------------------------------------------------------
	// Neutral statistics
	// ---------------------------------------------------------------------

	struct TwoPatchNeutralSetup {
		Landscape* pLandscape;
		Species* pSpecies;
		vector<Patch*> patches;
		set<int> patchList;
		int nbInds = 0;
	};

	// one locus, two patches, genotypes given per individual
	TwoPatchNeutralSetup makeNeutralSetup(const vector<vector<pair<int, int>>>& genotypes) {
		TwoPatchNeutralSetup s;
		const int genomeSz = 1;
		s.pLandscape = new Landscape;
		for (int i = 0; i < (int)genotypes.size(); i++) {
			Patch* p = s.pLandscape->newPatch(i + 1);
			Cell* c = new Cell(i, 0, p, 0);
			p->addCell(c, i, 0);
			s.patches.push_back(p);
			s.patchList.insert(p->getPatchNum());
		}
		s.pSpecies = createDefaultSpecies();
		s.pSpecies->setDemogr(createDefaultDiploidDemogrParams());
		s.pSpecies->setGeneticParameters(set<int>{genomeSz - 1}, genomeSz, 0.0,
			s.patchList, "all", { 1 }, 1);
		SpeciesTrait* spTr = createTestNeutralSpTrait(1, { 0 }, true);
		s.pSpecies->addTrait(TraitType::NEUTRAL, *spTr);

		for (int p = 0; p < (int)genotypes.size(); p++) {
			Population* pPop = new Population(s.pSpecies, s.patches[p], 0, 1);
			for (auto [a, b] : genotypes[p]) {
				Individual* pInd = new Individual(s.pSpecies, s.patches[p]->getCell(0), s.patches[p], 1, 0, 0, 0.0, false, 1);
				pInd->setUpGenes(s.pSpecies, 1);
				pInd->overrideGenotype(NEUTRAL, createTestNeutralGenotype(genomeSz, true, (unsigned char)a, (unsigned char)b));
				pPop->recruit(pInd);
				s.nbInds++;
			}
			pPop->sampleIndsWithoutReplacement("all", { 1 });
		}
		return s;
	}

	// With a single locus, the per-locus F-statistics must equal the global ones
	void test_perLocusFit_equals_global_for_one_locus() {
		auto s = makeNeutralSetup({ { {0,1}, {0,0}, {0,1} }, { {1,1}, {0,1}, {1,1} } });
		NeutralStatsManager nsm(s.patchList.size(), 1);
		nsm.updateAllNeutralTables(s.pSpecies, s.pLandscape, s.patchList);
		nsm.calculateFstatWC(s.patchList, s.nbInds, 1, 2, s.pSpecies, s.pLandscape, false);
		assert(fabs(nsm.getPerLocusFst(0) - nsm.getFstWC()) < 1e-9);
		assert(fabs(nsm.getPerLocusFis(0) - nsm.getFisWC()) < 1e-9);
		assert(fabs(nsm.getPerLocusFit(0) - nsm.getFitWC()) < 1e-9);
	}

	// A patch in which every sampled individual is heterozygous has Ho = 1
	void test_patch_heterozygosity_not_doubled() {
		auto s = makeNeutralSetup({ { {0,1}, {0,1}, {1,0} } });
		for (Patch* p : s.patches) p->getPopn(s.pSpecies)->updatePopNeutralTables();
		Community comm(s.pLandscape);
		const float het = comm.getPatchHet(s.pSpecies, s.patches[0]->getPatchNum(), 0);
		assert(fabs(het - 1.0f) < 1e-6);
	}

	// All loci monomorphic: F-statistics cannot be computed and are NaN (written as NA), Fis included
	void test_fstat_monomorphic_is_nan() {
		auto s = makeNeutralSetup({ { {0,0}, {0,0} }, { {0,0}, {0,0} } });
		NeutralStatsManager nsm(s.patchList.size(), 1);
		nsm.updateAllNeutralTables(s.pSpecies, s.pLandscape, s.patchList);
		nsm.calculateFstatWC(s.patchList, s.nbInds, 1, 2, s.pSpecies, s.pLandscape, false);
		assert(std::isnan(nsm.getFstWC()));
		assert(std::isnan(nsm.getFitWC()));
		assert(std::isnan(nsm.getFisWC())); // was 0 before
		assert(std::isnan(nsm.getPerLocusFst(0)));
		assert(std::isnan(nsm.getPerLocusFis(0)));
		assert(std::isnan(nsm.getPerLocusFit(0)));
	}

	// ---------------------------------------------------------------------
	// Genetic traits
	// ---------------------------------------------------------------------

	// Ecological plausibility: a heterozygote carrying one deleterious allele
	// (s, h) and one wild-type allele must have fitness 1 - h*s.
	// With the relative-dominance formula h_A / (h_A + h_B) and h_wildtype = 0,
	// every mutation becomes fully dominant (fitness 1 - s) irrespective of h.
	void test_genetic_load_heterozygote_with_wildtype() {
		const int genomeSz = 1;
		Landscape ls;
		Patch* pPatch = ls.newPatch(1);
		Cell* pCell = new Cell(0, 0, pPatch, 0);
		pPatch->addCell(pCell, 0, 0);
		Species* pSpecies = createDefaultSpecies();
		pSpecies->setDemogr(createDefaultDiploidDemogrParams());
		pSpecies->setGeneticParameters(set<int>{genomeSz - 1}, genomeSz, 0.0, set<int>{}, "none", set<int>{}, 0);
		const map<GenParamType, float> distParams{ {MIN, 0.0}, {MAX, 0.0} };
		SpeciesTrait* spTr = new SpeciesTrait(TraitType::GENETIC_LOAD1, sex_t::NA, { 0 },
			ExpressionType::MULTIPLICATIVE, { 0 },
			DistributionType::NONE, distParams, DistributionType::UNIFORM, distParams,
			true, 0.0, DistributionType::UNIFORM, distParams, DistributionType::UNIFORM, distParams,
			2, false);
		pSpecies->addTrait(TraitType::GENETIC_LOAD1, *spTr);
		Individual ind(pSpecies, pCell, pPatch, 0, 0, 0, 0.0, false, 0);
		ind.setUpGenes(pSpecies, 1);

		const float s = 0.5f, h = 0.2f; // partially recessive deleterious allele
		ind.overrideGenotype(GENETIC_LOAD1, createTestGenotype(genomeSz, true, s, 0.0f, h, 0.0f));
		const float w = ind.getTrait(GENETIC_LOAD1)->express();
		assert(fabs(w - (1.0f - h * s)) < 1e-6); // 0.9, not 0.5
	}

	// Ecological plausibility: evolving settlement slopes must be allowed to
	// become negative. With p_s = S0 / (1 + exp(-(N/K - beta) * alpha)),
	// settlement only decreases with density if alpha < 0 (eqn. 16 of the manual).
	void test_settlement_alpha_can_be_negative() {
		const map<GenParamType, float> init{ {MIN, -2.0}, {MAX, -2.0} };
		const map<GenParamType, float> mut{ {MIN, 0.0}, {MAX, 0.0} };
		SpeciesTrait spTr(TraitType::S_ALPHA, sex_t::NA, { 0 }, ExpressionType::ADDITIVE, { 0 },
			DistributionType::UNIFORM, init, DistributionType::NONE, {},
			true, 0.0, DistributionType::UNIFORM, mut, DistributionType::NONE, {}, 1, false);
		DispersalTrait trait(&spTr);
		assert(trait.express() < 0.0f);
	}

	// A neutral trait without the mandatory MAX parameter must raise a clear
	// error instead of dereferencing map::end()
	void test_neutral_trait_missing_max_throws() {
		SpeciesTrait spTr(TraitType::NEUTRAL, sex_t::NA, { 0 }, ExpressionType::NOTEXPR, { 0 },
			DistributionType::UNIFORM, { {MAX, 3.0} }, DistributionType::NONE, {},
			true, 0.0, DistributionType::KAM, {} /* no MAX */, DistributionType::NONE, {}, 2, false);
		bool thrown = false;
		try { NeutralTrait t(&spTr); }
		catch (const logic_error&) { thrown = true; }
		assert(thrown);
	}

	// A trait without any gene position (e.g. Positions = integer(0) in R) must be
	// rejected when it is set up, instead of crashing at the first diploid inheritance
	void test_trait_without_positions_throws() {
		for (const TraitType trType : { TraitType::NEUTRAL, TraitType::E_D0, TraitType::GENETIC_LOAD1 }) {
			bool thrown = false;
			try {
				SpeciesTrait spTr(trType, sex_t::NA, {} /* no positions */, ExpressionType::NOTEXPR, {},
					DistributionType::UNIFORM, { {MAX, 3.0} }, DistributionType::NONE, {},
					true, 0.0, DistributionType::KAM, { {MAX, 3.0} }, DistributionType::NONE, {}, 2, false);
			}
			catch (const logic_error&) { thrown = true; }
			assert(thrown);
		}
	}

	// ---------------------------------------------------------------------
	// Dispersal
	// ---------------------------------------------------------------------

	// Ecological plausibility: an individual that waited in the matrix (status 3)
	// must resume kernel dispersal from its CURRENT location (manual 2.5.3),
	// not be put back into its natal patch.
	// SMS perception at the landscape boundary and at no-data cells:
	// with a reflecting (non-absorbing) boundary, cells that cannot be entered are left
	// out of the effective cost, so that cells next to the boundary stay reachable;
	// with an absorbing boundary they are perceived with the absorbing no-data cost
	void test_sms_perception_at_boundary_and_nodata() {
		const int dim = 10;
		landParams lp = makeLandParams(dim, dim);
		Landscape ls;
		ls.setLandParams(lp, true);
		ls.setCellArray();
		for (int x = 0; x < dim; x++)
			for (int y = 0; y < dim; y++)
				if (!(x == 5 && y == 5)) ls.addCellToLand(new Cell(x, y, (Patch*)nullptr, 0)); // (5,5) is no-data
		Species sp;
		sp.createHabK(1);
		sp.setHabK(0, 10.0);
		sp.createHabCostMort(1);
		sp.setHabCost(0, 2); // every cell costs 2
		ls.allocatePatches(&sp);
		Cell* start = ls.findCell(0, 5);
		Individual ind(&sp, start, start->getPatch(), 1, 1, 0, 0.0, false, 0);

		for (short prmethod = 1; prmethod <= 3; prmethod++) {
			// at the western boundary (0,5), PR = 3: the step north perceives x = -1..1,
			// of which x = -1 lies beyond the boundary
			array3x3f w = ind.getHabMatrix(&ls, &sp, 0, 5, 3, prmethod, 0, false);
			assert(std::abs(w.cell[1][2] - 2.0f) < 1e-4f); // north: only the cells inside count
			assert(std::abs(w.cell[2][1] - 2.0f) < 1e-4f); // east: all inside
			assert(w.cell[0][1] == 0.0f);                   // west: nothing inside to perceive
			// next to the no-data cell: from (3,5) the step east perceives x = 4..6, y = 4..6
			w = ind.getHabMatrix(&ls, &sp, 3, 5, 3, prmethod, 0, false);
			assert(std::abs(w.cell[2][1] - 2.0f) < 1e-4f);
		}
		// absorbing boundary: cells beyond the boundary have the absorbing no-data cost
		array3x3f w = ind.getHabMatrix(&ls, &sp, 0, 5, 3, 1, 0, true);
		assert(std::abs(w.cell[1][2] - (3.0f * gAbsorbingNoDataCost + 6.0f * 2.0f) / 9.0f) < 1e-3f);
		w = ind.getHabMatrix(&ls, &sp, 3, 5, 3, 1, 0, true);
		assert(std::abs(w.cell[2][1] - (gAbsorbingNoDataCost + 8.0f * 2.0f) / 9.0f) < 1e-3f);
	}

	void test_kernel_waiting_individual_restarts_from_current_cell() {
		const int dimX = 31;
		landParams lp = makeLandParams(dimX, 1);
		Landscape ls;
		ls.setLandParams(lp, true);
		ls.setCellArray();
		Cell* natal = new Cell(0, 0, (Patch*)nullptr, 0); // suitable
		ls.addCellToLand(natal);
		vector<Cell*> row{ natal };
		for (int x = 1; x < dimX; x++) {
			Cell* c = new Cell(x, 0, (Patch*)nullptr, 1); // matrix
			ls.addCellToLand(c);
			row.push_back(c);
		}
		Species sp;
		setUpKernelSpecies(sp, 1.0f, true, false);
		demogrParams d = sp.getDemogrParams(); d.stageStruct = true; sp.setDemogr(d);
		stageParams stg = sp.getStageParams(); stg.nStages = 2; sp.setStage(stg);
		ls.allocatePatches(&sp);
		ls.updateCarryingCapacity(&sp, 0, 0);

		int nearNatal = 0;
		const int nReps = 50;
		for (int r = 0; r < nReps; r++) {
			Individual ind(&sp, natal, natal->getPatch(), 1, 1, 0, 0.0, false, 0);
			for (int x = 1; x <= 20; x++) ind.moveto(row[x]); // walk to x = 20
			ind.setStatus(3);         // waiting in the matrix ...
			ind.ageIncrement(1000);   // ... and released for the next dispersal event
			assert(ind.getStatus() == 1);
			ind.moveKernel(&ls, &sp, false);
			if (ind.getCurrCell() != nullptr && ind.getCurrCell()->getLocn().x < 10) nearNatal++;
		}
		// mean dispersal distance is one cell: from x = 20, reaching x < 10 is (nearly) impossible
		assert(nearNatal == 0);
	}

	// Waiting kernel dispersers may jump at most MaxSteps times: after the last
	// allowed jump an individual that has not found suitable habitat dies (status 6)
	// instead of waiting again; without MaxSteps (default) it keeps waiting
	void test_kernel_waiting_limited_by_max_steps() {
		const int dimX = 31;
		landParams lp = makeLandParams(dimX, 1);
		Landscape ls;
		ls.setLandParams(lp, true);
		ls.setCellArray();
		Cell* natal = new Cell(0, 0, (Patch*)nullptr, 0); // suitable
		ls.addCellToLand(natal);
		for (int x = 1; x < dimX; x++) ls.addCellToLand(new Cell(x, 0, (Patch*)nullptr, 1)); // matrix
		Species sp;
		setUpKernelSpecies(sp, 3.0f, true, false);
		demogrParams d = sp.getDemogrParams(); d.stageStruct = true; sp.setDemogr(d);
		stageParams stg = sp.getStageParams(); stg.nStages = 2; sp.setStage(stg);
		sp.setSettRules(1, 0, sp.getSettRules(0, 0)); // same rules (wait) for stage 1
		ls.allocatePatches(&sp);
		ls.updateCarryingCapacity(&sp, 0, 0);

		for (int maxSteps : { 0, 2 }) { // 0 = not applied
			settleSteps steps; steps.minSteps = 0; steps.maxSteps = maxSteps; steps.maxStepsYr = 0;
			sp.setSteps(1, 0, steps);
			for (int r = 0; r < 20; r++) {
				Individual ind(&sp, natal, natal->getPatch(), 1, 1, 0, 0.0, false, 0);
				ind.setStatus(1);
				ind.moveKernel(&ls, &sp, false); // jump 1: lands in the matrix
				if (ind.getCurrCell() == nullptr) continue; // left the landscape
				assert(ind.getNbKernelJumps() == 1);
				assert(ind.getStatus() == 3); // waits
				ind.ageIncrement(1000);         // released for the next dispersal event
				ind.moveKernel(&ls, &sp, false); // jump 2
				if (ind.getCurrCell() == nullptr || ind.getCurrCell() == natal) continue;
				assert(ind.getNbKernelJumps() == 2);
				if (maxSteps == 2) assert(ind.getStatus() == 6); // limit reached: dies
				else assert(ind.getStatus() == 3);               // no limit: waits again
			}
		}
	}

	// Habitat-dependent per-step mortality: 1.0 (lethal habitat, e.g. a barrier) is
	// allowed, values outside [0, 1] are rejected instead of being ignored
	void test_habitat_step_mortality_range() {
		Species sp;
		sp.createHabCostMort(2);
		sp.setHabMort(0, 1.0);
		assert(sp.getHabMort(0) == 1.0);
		sp.setHabMort(1, 0.0);
		assert(sp.getHabMort(1) == 0.0);
		bool thrown = false;
		try { sp.setHabMort(1, 1.2); }
		catch (const invalid_argument&) { thrown = true; }
		assert(thrown);
		thrown = false;
		try { sp.setHabMort(1, -0.1); }
		catch (const invalid_argument&) { thrown = true; }
		assert(thrown);
	}

	// An individual that crossed an absorbing boundary has no current cell;
	// the "go to neighbouring cell" settlement rule must not dereference it
	void test_settlement_neighbour_rule_absorbed_individual() {
		landParams lp = makeLandParams(3, 3);
		Landscape ls;
		ls.setLandParams(lp, true);
		ls.setCellArray();
		for (int x = 0; x < 3; x++) for (int y = 0; y < 3; y++)
			ls.addCellToLand(new Cell(x, y, (Patch*)nullptr, (x == 0 && y == 0) ? 0 : 1));
		Species sp;
		setUpKernelSpecies(sp, 1000.0f, false, true); // huge kernel -> leaves landscape
		ls.allocatePatches(&sp);
		ls.updateCarryingCapacity(&sp, 0, 0);
		Cell* natal = ls.findCell(0, 0);

		Individual* pInd = nullptr;
		for (int attempt = 0; attempt < 100; attempt++) {
			delete pInd;
			pInd = new Individual(&sp, natal, natal->getPatch(), 1, 0, 0, 0.0, false, 0);
			pInd->setStatus(1);
			pInd->moveKernel(&ls, &sp, true); // absorbing boundaries
			if (pInd->getCurrCell() == nullptr) break;
		}
		assert(pInd->getCurrCell() == nullptr);
		assert(pInd->getStatus() == 12); // absorbed

		std::map<Species*, vector<Individual*>> pool{ { &sp, { pInd } } };
		SubCommunity::resolveSettlement(pool, &ls); // must not crash
		assert(pInd->getStatus() == 12); // stays absorbed, no neighbouring cell search
		delete pInd;
	}

	// ---------------------------------------------------------------------
	// Landscape generation
	// ---------------------------------------------------------------------

	// Fractal landscapes with X != Y (allowed by the manual, e.g. 33 x 65)
	// must not read outside the arena (diamond step used ky2 for the x index)
	void test_fractal_non_square() {
		vector<land> a = fractal_landscape(9, 17, 0.5, 0.5, 100.0, 1.0);
		assert((int)a.size() == 9 * 17);
		vector<land> b = fractal_landscape(17, 9, 0.5, 0.5, 100.0, 1.0);
		assert((int)b.size() == 9 * 17);
	}

	// new[] must be paired with delete[] (ASan: alloc-dealloc-mismatch)
	void test_connect_matrix_delete() {
		Landscape ls;
		ls.newPatch(0); ls.newPatch(1); ls.newPatch(2);
		ls.createConnectMatrix();
		ls.incrConnectMatrix(1, 2);
		ls.deleteConnectMatrix();
	}

	// ---------------------------------------------------------------------
	// Harvesting (branch culling)
	// ---------------------------------------------------------------------

	// Harvested individuals must leave the living population immediately
	// (no longer counted for density dependence, reproduction or output),
	// carry status 11 and be deleted exactly once in survival1().
	void test_harvest_removes_individuals_immediately() {
		Landscape* pLandscape = new Landscape;
		Patch* pPatch = pLandscape->newPatch(1);
		Cell* pCell = new Cell(0, 0, pPatch, 0);
		pPatch->addCell(pCell, 0, 0);
		Species* pSpecies = createDefaultSpecies();
		pSpecies->setDemogr(createDefaultHaploidDemogrParams());
		Population pop(pSpecies, pPatch, 0, 1);
		for (int i = 0; i < 6; i++)
			pop.recruit(new Individual(pSpecies, pCell, pPatch, 1, 2, 0, 0.0, false, 1));
		assert(pop.getNbInds() == 6);

		pop.sampleIndividuals(3, -9, -9, -9, -9);
		vector<Individual*> harvested;
		const int n = pop.getStats(pPatch->getDemoScaling()).nInds;
		for (int j = 0; j < n; j++) {
			Individual* h = pop.harvestIndividual(1.0, j);
			if (h != nullptr) harvested.push_back(h);
		}
		pop.clean();
		assert(harvested.size() == 3);
		for (Individual* h : harvested) assert(h->getStats().status == 11);
		assert(pop.getNbInds() == 3);                               // counts updated at once
		assert(pop.getStats(pPatch->getDemoScaling()).nInds == 3);  // removed from inds

		pop.survival1();                    // deletes the harvested individuals (ASan: no double free / leak)
		assert(pop.getNbInds() == 3);       // no second decrement
	}

	// An invalid harvesting event must not cancel the remaining events of the year
	void test_harvest_invalid_event_skips_only_itself() {
		Landscape* pLandscape = new Landscape;
		landParams lp = makeLandParams(1, 1);
		lp.patchModel = true;
		pLandscape->setLandParams(lp, true);
		Patch* pPatch = pLandscape->newPatch(1);
		Cell* pCell = new Cell(0, 0, pPatch, 0);
		pPatch->addCell(pCell, 0, 0);
		Species* pSpecies = createDefaultSpecies();
		pSpecies->setDemogr(createDefaultHaploidDemogrParams());
		Population* pPop = new Population(pSpecies, pPatch, 0, 1);
		for (int i = 0; i < 4; i++)
			pPop->recruit(new Individual(pSpecies, pCell, pPatch, 1, 2, 0, 0.0, false, 1));

		const int yr = 5;
		harvestingParams h;
		h.harvesting_success = 1.0;
		h.harvesting_years = { yr };
		locn missing; missing.x = 99; missing.y = -9;   // patch 99 does not exist
		locn valid; valid.x = 1; valid.y = -9;
		h.harvestLoc[yr] = { missing, valid };
		h.harvestThres[yr] = { 0, 0 };
		h.harvestNb[yr] = { 2, 2 };
		h.harvestMin_age[yr] = { -9, -9 };
		h.harvestMax_age[yr] = { -9, -9 };
		h.harvestStage[yr] = { -9, -9 };
		h.harvestSex[yr] = { -9, -9 };
		Management m;
		m.setHarvestingParams(h);
		m.harvest(yr, pLandscape, pSpecies);
		assert(pPop->getNbInds() == 2); // second event ran although the first was invalid

		// a year without events must be ignored safely
		m.harvest(yr + 1, pLandscape, pSpecies);
		assert(pPop->getNbInds() == 2);
		delete pPop;
	}

	// Translocated individuals (status 10) must be available for harvesting,
	// but never for another translocation
	void test_harvest_translocated_individual() {
		Landscape* pLandscape = new Landscape;
		Patch* pPatch = pLandscape->newPatch(1);
		Cell* pCell = new Cell(0, 0, pPatch, 0);
		pPatch->addCell(pCell, 0, 0);
		Species* pSpecies = createDefaultSpecies();
		pSpecies->setDemogr(createDefaultHaploidDemogrParams());
		Population pop(pSpecies, pPatch, 0, 1);
		Individual* pTrans = new Individual(pSpecies, pCell, pPatch, 1, 2, 0, 0.0, false, 1);
		pTrans->setStatus(10);
		pop.recruit(pTrans);
		pop.recruit(new Individual(pSpecies, pCell, pPatch, 1, 2, 0, 0.0, false, 1));

		vector<Individual*> forHarvest = pop.getIndsWithCharacteristics(-9, -9, -9, -9, true);
		assert(std::count(forHarvest.begin(), forHarvest.end(), pTrans) == 1);
		vector<Individual*> forTransloc = pop.getIndsWithCharacteristics(-9, -9, -9, -9);
		assert(std::count(forTransloc.begin(), forTransloc.end(), pTrans) == 0);
	}

	
	// checkDataCell() is called while reading management parameters, before an
	// artificial landscape has been generated: it must not dereference the
	// (not yet allocated) cell array, but check the bounds only
	void test_checkDataCell_before_cells_exist() {
		Landscape ls;
		landParams lp = makeLandParams(20, 10);
		ls.setLandParams(lp, true);              // no setCellArray(): cells == 0
		assert(ls.checkDataCell(5, 7));
		assert(!ls.checkDataCell(20, 0));
		assert(!ls.checkDataCell(0, 10));
		assert(!ls.checkDataCell(-1, 0));

		ls.setCellArray();                       // once cells exist, no-data cells are rejected
		assert(!ls.checkDataCell(5, 7));
		ls.addCellToLand(new Cell(5, 7, (Patch*)nullptr, 0));
		assert(ls.checkDataCell(5, 7));
	}

	// PR #80: disperseOnLoss is an emigration rule now and also applies without stage structure.
	// A destroyed patch (K = 0) lets all individuals emigrate (status 1) if set, otherwise they die.
	void test_disperse_on_loss_non_structured() {
		for (bool disperse : { true, false }) {
			Landscape* pLandscape = new Landscape;
			Patch* pPatch = pLandscape->newPatch(1); // no carrying capacity set: K = 0
			Cell* pCell = new Cell(0, 0, pPatch, 0);
			pPatch->addCell(pCell, 0, 0);
			Species* pSpecies = createDefaultSpecies();
			pSpecies->setDemogr(createDefaultHaploidDemogrParams()); // stageStruct = false
			emigRules e = pSpecies->getEmigRules();
			e.disperseOnLoss = disperse;
			pSpecies->setEmigRules(e);
			SubCommunity sc(pPatch, 1);
			Population* pPop = sc.newPopn(pLandscape, pSpecies, pPatch, 0);
			for (int i = 0; i < 5; i++)
				pPop->recruit(new Individual(pSpecies, pCell, pPatch, 1, 2, 0, 0.0, false, 1));
			assert(pPatch->getK() <= 0.0);

			sc.patchChange();

			if (disperse) {
				vector<Individual*> inds = pPop->getIndividualsInStage(1);
				assert(inds.size() == 5);
				for (Individual* pInd : inds) assert(pInd->getStats().status == 1);
			}
			else assert(pPop->getNbInds() == 0);
		}
	}

	const std::map<string, std::function<void()>>& bugfixTests() {
		static const std::map<string, std::function<void()>> tests{
			{ "getRNG_advances_state", test_getRNG_advances_state },
			{ "species_diploid_initialised", test_species_diploid_initialised },
			{ "ddweights_maximal_dimension", test_ddweights_maximal_dimension },
			{ "getSpTrait_missing_trait_throws", test_getSpTrait_missing_trait_throws },
			{ "paramSim_roundtrip_saveVisits", test_paramSim_roundtrip_saveVisits },
			{ "cell_changeHabIndex_out_of_range", test_cell_changeHabIndex_out_of_range },
			{ "patch_demoscaling_missing_layer", test_patch_demoscaling_missing_layer },
			{ "translocation_max_age_filter", test_translocation_max_age_filter },
			{ "asexual_offspring_are_female", test_asexual_offspring_are_female },
			{ "perLocusFit_equals_global_for_one_locus", test_perLocusFit_equals_global_for_one_locus },
			{ "patch_heterozygosity_not_doubled", test_patch_heterozygosity_not_doubled },
			{ "fstat_monomorphic_is_nan", test_fstat_monomorphic_is_nan },
			{ "genetic_load_heterozygote_with_wildtype", test_genetic_load_heterozygote_with_wildtype },
			{ "settlement_alpha_can_be_negative", test_settlement_alpha_can_be_negative },
			{ "neutral_trait_missing_max_throws", test_neutral_trait_missing_max_throws },
			{ "trait_without_positions_throws", test_trait_without_positions_throws },
			{ "sms_perception_at_boundary_and_nodata", test_sms_perception_at_boundary_and_nodata },
			{ "kernel_waiting_individual_restarts_from_current_cell", test_kernel_waiting_individual_restarts_from_current_cell },
			{ "kernel_waiting_limited_by_max_steps", test_kernel_waiting_limited_by_max_steps },
			{ "habitat_step_mortality_range", test_habitat_step_mortality_range },
			{ "settlement_neighbour_rule_absorbed_individual", test_settlement_neighbour_rule_absorbed_individual },
			{ "fractal_non_square", test_fractal_non_square },
			{ "connect_matrix_delete", test_connect_matrix_delete },
			{ "harvest_removes_individuals_immediately", test_harvest_removes_individuals_immediately },
			{ "harvest_invalid_event_skips_only_itself", test_harvest_invalid_event_skips_only_itself },
			{ "harvest_translocated_individual", test_harvest_translocated_individual },
			{ "checkDataCell_before_cells_exist", test_checkDataCell_before_cells_exist },
			{ "disperse_on_loss_non_structured", test_disperse_on_loss_non_structured },
		};
		return tests;
	}
} // namespace

// Run a single regression test by name; returns false if the name is unknown
bool runBugfixTest(const string& name) {
	auto it = bugfixTests().find(name);
	if (it == bugfixTests().end()) return false;
	it->second();
	return true;
}

vector<string> listBugfixTests() {
	vector<string> names;
	for (auto& [name, f] : bugfixTests()) names.push_back(name);
	return names;
}

void testBugfixes() {
	for (auto& [name, f] : bugfixTests()) f();
}

#endif // UNIT_TESTS
