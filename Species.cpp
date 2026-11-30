/*----------------------------------------------------------------------------
 *
 *	Copyright (C) 2026 Greta Bocedi, Stephen C.F. Palmer, Justin M.J. Travis, Anne-Kathleen Malchow, Roslyn Henry, Théo Pannetier, Jette Wolff, Damaris Zurell
 *
 *	This file is part of RangeShifter.
 *
 *	RangeShifter is free software: you can redistribute it and/or modify
 *	it under the terms of the GNU General Public License as published by
 *	the Free Software Foundation, either version 3 of the License, or
 *	(at your option) any later version.
 *
 *	RangeShifter is distributed in the hope that it will be useful,
 *	but WITHOUT ANY WARRANTY; without even the implied warranty of
 *	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *	GNU General Public License for more details.
 *
 *	You should have received a copy of the GNU General Public License
 *	along with RangeShifter. If not, see <https://www.gnu.org/licenses/>.
 *
 --------------------------------------------------------------------------*/


 //---------------------------------------------------------------------------

#include "Species.h"
#include "Cell.h"
#include "Landscape.h"
//---------------------------------------------------------------------------

Species::Species(const short& repro, const short& nbRepSeasons, const bool& hasStgStruct, const short& nStg, const bool& usesMovtProc, const short& movementType) :
	repType{repro},
	repSeasons{nbRepSeasons},
	stageStruct{hasStgStruct},
	nStages{nStg},
	usesMovtProcess{usesMovtProc},
	moveType{movementType}
{
	diploid = (repro == 1 || repro == 2); // was only set in setDemogr()
	// initialise demographic parameters
	propMales = 0.0;
	harem = 1.0;
	bc = 1.0;
	lambda = 1.5;
	fecSD = -9.0; // < 0: Poisson-distributed fecundity (default)
	maxOffspring = -9; // < 0: no upper limit (default)
	probRep = 1.0;
	repInterval = 0;
	maxAge = 1000;
	survival = 1;
	fecDens = false;
	fecStageDens = false;
	devDens = false;
	devStageDens = false;
	survDens = false;
	survStageDens = false;
	fecSpatial = false;
	survSpatial = false;
	devSpatial = false;
	disperseOnLoss = false;
	for (int i = 0; i < gMaxNbStages; i++) {
		for (int j = 0; j < gMaxNbSexes; j++) {
			fec[i][j] = 0.0;
			dev[i][j] = 0.0;
			surv[i][j] = 0.0;
			minAge[i][j] = 0;
			fecLayer[i][j] = -9;
			devLayer[i][j] = -9;
			survLayer[i][j] = -9;
		}
	}
	devCoeff = survCoeff = 1.0;
	ddwtFec = ddwtDev = ddwtSurv = 0;
	ddwtFecDim = ddwtDevDim = ddwtSurvDim = 0;
	habK = 0;
	habDimK = 0;
	minRK = 1.0;
	maxRK = 2.0;

	// initialise emigration parameters
	densDepEmig = false;
	stgDepEmig = false;
	sexDepEmig = false;
	indVarEmig = false;
	emigStage = 0;
	for (int i = 0; i < gMaxNbStages; i++) {
		for (int j = 0; j < gMaxNbSexes; j++) {
			d0[i][j] = 0.0;
			alphaEmig[i][j] = 0.0;
			betaEmig[i][j] = 1.0;
		}
	}
	// initialise transfer parameters
	stgDepTrfr = false;
	sexDepTrfr = false;
	distMort = false;
	indVarTrfr = false;
	twinKern = false;
	habMort = false;
	costMap = false;
	for (int i = 0; i < gMaxNbStages; i++) {
		for (int j = 0; j < gMaxNbSexes; j++) {
			meanDist1[i][j] = 100.0f;
			meanDist2[i][j] = 1000.0f;
			probKern1[i][j] = 0.99f;
			perceptionAcc[i][j] = 0.0f;
		}
	}
	perceptRules = trfrPerceptionRules{}; // defaults: 100 rejections, no transfer map
	pr = 1;
	prMethod = 1;
	memSize = 1;
	goalType = 0;
	dp = 1.0;
	gb = 1.0;
	alphaDB = 1.0;
	betaDB = 100000;
	stepMort = 0.0;
	stepLength = 10.0;
	rho = 0.9f;
	habStepMort = 0;
	habCost = 0;
	fixedMort = 0.0;
	mortAlpha = 0.0;
	mortBeta = 1.0;
	habDimTrfr = 0;
	straightenPath = false;
	fullKernel = false;
	// initialise settlement parameters
	stgDepSett = false;
	sexDepSett = false;
	indVarSett = false;
	for (int i = 0; i < gMaxNbStages; i++) {
		for (int j = 0; j < gMaxNbSexes; j++) {
			densDepSett[i][j] = false;
			wait[i][j] = false;
			go2nbrLocn[i][j] = false;
			findMate[i][j] = false;
			maxStepsYr[i][j] = 99999999;
			minSteps[i][j] = 0;
			maxSteps[i][j] = 99999999;
			s0[i][j] = 1.0;
			alphaS[i][j] = 0.0;
			betaS[i][j] = 1.0;
		}
	}
	// initialise attribute defaults
	spNum = 0;
	resetGeneticParameters();
}

Species::~Species() {
	// demographic parameters
	if (habK != NULL) deleteHabK();
	if (ddwtFec != 0) deleteDDwtFec();
	if (ddwtDev != 0) deleteDDwtDev();
	if (ddwtSurv != 0) deleteDDwtSurv();
	// transfer parameters
	if (habCost != 0 || habStepMort != 0) deleteHabCostMort();
}

short Species::getSpNum(void) { return spNum; }

//---------------------------------------------------------------------------

// Demographic functions

void Species::setDemogr(const demogrParams d) {
	if (d.repType >= 0 && d.repType <= 2) repType = d.repType;
	if (d.repType == 1 || d.repType == 2) diploid = true;
	else diploid = false;
	if (d.repSeasons >= 1) repSeasons = d.repSeasons;
	stageStruct = d.stageStruct;
	if (d.propMales > 0.0 && d.propMales < 1.0) propMales = d.propMales;
	if (d.harem > 0.0) harem = d.harem;
	if (d.bc > 0.0) bc = d.bc;
	if (d.lambda > 0.0) lambda = d.lambda;
	fecSD = d.fecSD;
	maxOffspring = d.maxOffspring;
}

demogrParams Species::getDemogrParams(void) {
	demogrParams d;
	d.repType = repType;
	d.repSeasons = repSeasons;
	d.stageStruct = stageStruct;
	d.propMales = propMales;
	d.harem = harem;
	d.bc = bc;
	d.lambda = lambda;
	d.fecSD = fecSD;
	d.maxOffspring = maxOffspring;
	return d;
}

short Species::getRepType(void) { return repType; }

bool Species::stageStructured(void) { return stageStruct; }

void Species::createHabK(short nhab) {
	if (nhab >= 0) {
		habDimK = nhab;
		if (habK != 0) deleteHabK();
		habK = new float[nhab];
		for (int i = 0; i < nhab; i++) habK[i] = 0.0;
	}
}

void Species::setHabK(short hx, float k) {
	if (hx >= 0 && hx < habDimK) {
		if (k >= 0.0) habK[hx] = k;
	}
}

float Species::getHabK(short hx) {
	float k = 0.0;
	if (hx >= 0 && hx < habDimK) k = habK[hx];
	return k;
}

float Species::getMaxK(void) {
	float k = 0.0;
	for (int i = 0; i < habDimK; i++) {
		if (habK[i] > k) k = habK[i];
	}
	return k;
}

// Transfer value of a habitat for the weighted kernel: K_h / max K (0 if no habitat has K > 0)
float Species::getHabTransfer(short hx) {
	if (hx < 0 || hx >= habDimK) return 0.0f;
	const float maxK = getMaxK();
	return (maxK > 0.0f) ? habK[hx] / maxK : 0.0f;
}

// Transfer value T (0-1) of a cell for the weighted kernel, derived from the landscape
// in the same way as carrying capacity (cf. Patch::setCarryingCapacity()):
// habitat codes: K_h / max K; % cover: cover-weighted K / max K; habitat quality: q / 100
// (user transfer maps are not implemented yet, see setPerceptionRules())
float Species::getTransferValue(const Cell* pCell, const short landIx,
	const short rasterType, const int nHab)
{
	Cell* c = const_cast<Cell*>(pCell); // Cell getters are not const
	float t = 0.0f;
	switch (rasterType) {
	case 0: // habitat codes
		t = getHabTransfer((short)c->getHabIndex(landIx));
		break;
	case 1: { // % cover
		const float maxK = getMaxK();
		if (maxK > 0.0f) {
			float k = 0.0f;
			for (int j = 0; j < nHab; j++) {
				const float q = c->getHabitat(j);
				if (q > 0.0f) k += q * getHabK((short)j) / 100.0f;
			}
			t = k / maxK;
		}
		break;
	}
	case 2: // habitat quality (0-100)
		t = c->getHabitat(landIx) / 100.0f;
		break;
	default:
		break;
	}
	if (t < 0.0f) t = 0.0f; // e.g. -1 returned for missing values
	if (t > 1.0f) t = 1.0f;
	return t;
}

void Species::deleteHabK(void) {
	if (habK != 0) {
		delete[] habK; habK = 0;
	}
}

void Species::setStage(const stageParams s) {
	if (s.nStages > 1) nStages = s.nStages;
	if (s.repInterval >= 0) repInterval = s.repInterval;
	if (s.maxAge >= 1) maxAge = s.maxAge;
	if (s.survival >= 0 && s.survival <= 2) survival = s.survival;
	if (s.probRep > 0.0 && s.probRep <= 1.0) probRep = s.probRep;
	fecDens = s.fecDens;
	fecStageDens = s.fecStageDens;
	devDens = s.devDens;
	devStageDens = s.devStageDens;
	survDens = s.survDens;
	survStageDens = s.survStageDens;
}

stageParams Species::getStageParams(void) {
	stageParams s;
	s.nStages = nStages; s.repInterval = repInterval; s.maxAge = maxAge;
	s.survival = survival; s.probRep = probRep;
	s.fecDens = fecDens; s.fecStageDens = fecStageDens;
	s.devDens = devDens; s.devStageDens = devStageDens;
	s.survDens = survDens; s.survStageDens = survStageDens;
	return s;
}

void Species::setFec(short stg, short sex, float f) {
	// NB fecundity for stage 0 must always be zero
	if (stg > 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes && f >= 0)
		fec[stg][sex] = f;
}

float Species::getFec(short stg, short sex) {
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes)
		return fec[stg][sex];
	else return 0.0;
}

float Species::getMaxFec(void) {
	float maxfec = 0.0;
	if (stageStruct) {
		for (int stg = 1; stg < gMaxNbStages; stg++) {
			if (fec[stg][0] > maxfec) maxfec = fec[stg][0];
		}
	}
	else maxfec = lambda;
	return maxfec;
}

void Species::setDev(short stg, short sex, float d) {
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes && d >= 0)
		dev[stg][sex] = d;
}

float Species::getDev(short stg, short sex) {
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes)
		return dev[stg][sex];
	else return 0.0;
}

void Species::setSurv(short stg, short sex, float s) {
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes && s >= 0)
		surv[stg][sex] = s;
}

float Species::getSurv(short stg, short sex) {
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes)
		return surv[stg][sex];
	else return 0.0;
}

void Species::setFecSpatial(bool spat) {
	fecSpatial = spat;
}

void Species::setDevSpatial(bool spat) {
	devSpatial = spat;
}

void Species::setSurvSpatial(bool spat) {
	survSpatial = spat;
}

void Species::setFecLayer(short stg,short sex,short l) {
if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes && l >= 0)
	fecLayer[stg][sex] = l;
}

short Species::getFecLayer(short stg,short sex) {
if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes)
	return fecLayer[stg][sex];
else return -9;
}

void Species::setDevLayer(short stg,short sex,short l) {
if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes && l >= 0)
	devLayer[stg][sex] = l;
}

short Species::getDevLayer(short stg,short sex) {
if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes)
	return devLayer[stg][sex];
else return -9;
}

void Species::setSurvLayer(short stg,short sex,short l) {
if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes && l >= 0)
	survLayer[stg][sex] = l;
}

short Species::getSurvLayer(short stg,short sex) {
if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes)
	return survLayer[stg][sex];
else return -9;
}

void Species::setMinAge(short stg, short sex, int age) {
	// NB min age for stages 0 & 1 must always be zero
	if (stg > 1 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes && age >= 0)
		minAge[stg][sex] = age;
}

short Species::getMinAge(short stg, short sex) {
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes)
		return minAge[stg][sex];
	else return 0;
}

void Species::setDensDep(float d, float s) {
	if (d > 0.0) devCoeff = d;
	if (s > 0.0) survCoeff = s;
}

densDepParams Species::getDensDep(void) {
	densDepParams d;
	d.devCoeff = devCoeff; d.survCoeff = survCoeff;
	return d;
}

void Species::createDDwtFec(short mSize) {
	if (mSize >= 0 && mSize <= (gMaxNbStages * gMaxNbSexes)) { // bugfix: was mSize<2*stages*sexes and thus would have failed for stages=10
		if (ddwtFec != 0) deleteDDwtFec();
		ddwtFecDim = mSize;
		ddwtFec = new float* [mSize];
		for (int i = 0; i < mSize; i++) {
			ddwtFec[i] = new float[mSize];
			for (int j = 0; j < mSize; j++) ddwtFec[i][j] = 1.0;
		}
	}
}

void Species::setDDwtFec(short row, short col, float f) {
	if (row >= 0 && row < ddwtFecDim && col >= 0 && col < ddwtFecDim)
		ddwtFec[row][col] = f;
}

float Species::getDDwtFec(short row, short col) {
	if (row >= 0 && row < ddwtFecDim && col >= 0 && col < ddwtFecDim)
		return ddwtFec[row][col];
	else return 0.0;
}

void Species::deleteDDwtFec(void) {
	if (ddwtFec != 0) {
		for (int i = 0; i < ddwtFecDim; i++) if (ddwtFec[i] != 0) {
			delete[] ddwtFec[i];
		}
		delete[] ddwtFec; ddwtFec = 0;
	}
}

void Species::createDDwtDev(short mSize) {
	if (mSize >= 0 && mSize <= (gMaxNbStages * gMaxNbSexes)) {// bugfix: was mSize<2*stages*sexes and thus would have failed for stages=10
		if (ddwtDev != 0) deleteDDwtDev();
		ddwtDevDim = mSize;
		ddwtDev = new float* [mSize];
		for (int i = 0; i < mSize; i++) {
			ddwtDev[i] = new float[mSize];
			for (int j = 0; j < mSize; j++) ddwtDev[i][j] = 1.0;
		}
	}
}

void Species::setDDwtDev(short row, short col, float f) {
	if (row >= 0 && row < ddwtDevDim && col >= 0 && col < ddwtDevDim)
		ddwtDev[row][col] = f;
}

float Species::getDDwtDev(short row, short col) {
	if (row >= 0 && row < ddwtDevDim && col >= 0 && col < ddwtDevDim)
		return ddwtDev[row][col];
	else return 0.0;
}

void Species::deleteDDwtDev(void) {
	if (ddwtDev != 0) {
		for (int i = 0; i < ddwtDevDim; i++) if (ddwtDev[i] != 0) {
			delete[] ddwtDev[i];
		}
		delete[] ddwtDev; ddwtDev = 0;
	}
}

void Species::createDDwtSurv(short mSize) {
	if (mSize >= 0 && mSize <= (gMaxNbStages * gMaxNbSexes)) {// bugfix: was mSize<2*stages*sexes and thus would have failed for stages=10
		if (ddwtSurv != 0) deleteDDwtSurv();
		ddwtSurvDim = mSize;
		ddwtSurv = new float* [mSize];
		for (int i = 0; i < mSize; i++) {
			ddwtSurv[i] = new float[mSize];
			for (int j = 0; j < mSize; j++) ddwtSurv[i][j] = 1.0;
		}
	}
}

void Species::setDDwtSurv(short row, short col, float f) {
	if (row >= 0 && row < ddwtSurvDim && col >= 0 && col < ddwtSurvDim)
		ddwtSurv[row][col] = f;
}

float Species::getDDwtSurv(short row, short col) {
	if (row >= 0 && row < ddwtSurvDim && col >= 0 && col < ddwtSurvDim)
		return ddwtSurv[row][col];
	else return 0.0;
}

void Species::deleteDDwtSurv(void) {
	if (ddwtSurv != 0) {
		for (int i = 0; i < ddwtSurvDim; i++) if (ddwtSurv[i] != 0) {
			delete[] ddwtSurv[i];
		}
		delete[] ddwtSurv; ddwtSurv = 0;
	}
}
//void Species::setMinMax(float min,float max) {
void Species::setMinMax(float min, float max) {
	if (min >= 0.0 && max > min) {
		minRK = min; maxRK = max;
	}
}
float Species::getMinMax(short opt) {
	if (opt == 0) return minRK;
	else return maxRK;
}

//---------------------------------------------------------------------------

bool Species::areMutationsOn(void) {
	return mutationsOn;
}

void Species::resetGeneticParameters() {
	mutationsOn = true;
	nbGeneticFitnessTraits = 0;
	genomeSize = -9999;
	recombinationRate = -9999;
	nPatchesToSample = 0;
	nIndsToSample = "";
	chromosomeEnds.clear();
	samplePatchList.clear();
}

bool Species::isDiploid() const {
	return diploid;
}

int Species::incrNbGenLoadTraits()
{
	nbGeneticFitnessTraits++;
	return nbGeneticFitnessTraits;
}

int Species::getNbGenLoadTraits() const
{
	return nbGeneticFitnessTraits;
}

void Species::addTrait(TraitType traitType, const SpeciesTrait& trait) {

	TraitType traitT = traitType;
	// hack to deal with multiple genetic load traits, could be handled better
	if (traitType == GENETIC_LOAD) {
		int n = incrNbGenLoadTraits();

		switch (n) {
		case 1:
		{
			traitT = GENETIC_LOAD1;
			break;
		}
		case 2:
		{
			traitT = GENETIC_LOAD2;
			break;
		}
		case 3:
		{
			traitT = GENETIC_LOAD3;
			break;
		}
		case 4:
		{
			traitT = GENETIC_LOAD4;
			break;
		}
		case 5:
		{
			traitT = GENETIC_LOAD5;
			break;
		}
		default:
		{
			cout << endl << ("Too many genetic load traits in Traits file, max = 5 \n");
			break;
		}
		}
	}
	spTraitTable.emplace(traitT, make_unique<SpeciesTrait>(trait));
	traitTypes.insert(traitT);
}

SpeciesTrait* Species::getSpTrait(TraitType trait) const {
	auto it = spTraitTable.find(trait);
	if (it == spTraitTable.end())
		throw runtime_error("Species trait " + to_string(trait) + " does not exist in the trait table.");
	return it->second.get();
}

void Species::clearTraitTable() {
	spTraitTable.clear();
	traitTypes.clear();
}

const set<TraitType>& Species::getTraitTypes() const {
	return traitTypes;
}

int Species::getNTraits() const {
	return static_cast<int>(spTraitTable.size());
}

int Species::getNPositionsForTrait(const TraitType trait) const {
	return this->getSpTrait(trait)->getPositionsSize();
}

int Species::getGenomeSize() const {
	return genomeSize;
}

float Species::getRecombinationRate() const {
	return recombinationRate;
}

const set<int>& Species::getChromosomeEnds() const {
	return chromosomeEnds;
}

//---------------------------------------------------------------------------

// Emigration functions
void Species::setEmigRules(const emigRules e) {
	densDepEmig = e.densDep;
	stgDepEmig = e.stgDep;
	sexDepEmig = e.sexDep;
	indVarEmig = e.indVar;
	emigStage = e.emigStage;
	disperseOnLoss = e.disperseOnLoss;
}

emigRules Species::getEmigRules(void) {
	emigRules e;
	e.densDep = densDepEmig;
	e.stgDep = stgDepEmig;
	e.sexDep = sexDepEmig;
	e.indVar = indVarEmig;
	e.emigStage = emigStage;
	e.disperseOnLoss = disperseOnLoss;
	return e;
}

void Species::setSpEmigTraits(const short stg, const short sex, const emigTraits e) {
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes) {
		if (e.d0 >= 0.0 && e.d0 <= 1.0) d0[stg][sex] = e.d0;
		alphaEmig[stg][sex] = e.alpha;
		betaEmig[stg][sex] = e.beta;
	}
}

emigTraits Species::getSpEmigTraits(short stg, short sex) {
	emigTraits e;
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes) {
		e.d0 = d0[stg][sex];
		e.alpha = alphaEmig[stg][sex];
		e.beta = betaEmig[stg][sex];
	}
	else {
		e.d0 = e.alpha = e.beta = 0.0;
	}
	return e;
}

float Species::getSpEmigD0(short stg, short sex) {
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes) {
		return d0[stg][sex];
	}
	else {
		return 0.0;
	}
}

//---------------------------------------------------------------------------

// Transfer functions

void Species::setTrfrRules(const transferRules t) {
	usesMovtProcess = t.usesMovtProc;
	stgDepTrfr = t.stgDep;
	sexDepTrfr = t.sexDep;
	distMort = t.distMort;
	indVarTrfr = t.indVar;
	twinKern = t.twinKern;
	habMort = t.habMort;
	moveType = t.moveType;
	costMap = t.costMap;
}

transferRules Species::getTransferRules(void) {
	transferRules t;
	t.usesMovtProc = usesMovtProcess; t.stgDep = stgDepTrfr; t.sexDep = sexDepTrfr;
	t.distMort = distMort; t.indVar = indVarTrfr;
	t.twinKern = twinKern;
	t.habMort = habMort;
	t.moveType = moveType; t.costMap = costMap;
	return t;
}

void Species::setFullKernel(bool k) {
	fullKernel = k;
}

bool Species::useFullKernel(void) { return fullKernel; }

void Species::setSpKernTraits(const short stg, const short sex,
	const trfrKernelParams k, const int resol)
{
	if (stg < 0 || stg >= gMaxNbStages || sex < 0 || sex >= gMaxNbSexes) return;

	// values <= 0 (e.g. -9) mean "not set here" (evolving kernel) and are ignored;
	// means below the resolution are allowed only with the 'use full kernel' option
	const float minDist = fullKernel ? 0.0f : (float)resol;
	if (k.meanDist1 > 0.0) {
		if (k.meanDist1 < minDist)
			throw invalid_argument("Kernel mean distance 1 (" + to_string(k.meanDist1)
				+ ") must be >= landscape resolution (" + to_string(resol)
				+ ") unless the full kernel is used.");
		meanDist1[stg][sex] = k.meanDist1;
	}
	if (k.meanDist2 > 0.0) {
		if (k.meanDist2 < minDist)
			throw invalid_argument("Kernel mean distance 2 (" + to_string(k.meanDist2)
				+ ") must be >= landscape resolution (" + to_string(resol)
				+ ") unless the full kernel is used.");
		meanDist2[stg][sex] = k.meanDist2;
	}
	if (k.probKern1 >= 0.0 && k.probKern1 <= 1.0) probKern1[stg][sex] = k.probKern1;
}

trfrKernelParams Species::getSpKernTraits(short stg, short sex) {
	trfrKernelParams k;
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes) {
		k.meanDist1 = meanDist1[stg][sex];
		k.meanDist2 = meanDist2[stg][sex];
		k.probKern1 = probKern1[stg][sex];
	}
	else {
		k.meanDist1 = 0.0; k.meanDist2 = 0.0; k.probKern1 = 1.0;
	}
	return k;
}

void Species::setSpPerception(const short stg, const short sex,
	const trfrPerceptionParams p)
{
	if (stg < 0 || stg >= gMaxNbStages || sex < 0 || sex >= gMaxNbSexes) return;
	// 0 <= perceptionAcc <= 1; written this way so that NaN fails too
	if (!(p.perceptionAcc >= 0.0f && p.perceptionAcc <= 1.0f))
		throw invalid_argument("Perception accuracy (" + to_string(p.perceptionAcc)
			+ ") must be between 0 and 1.");
	perceptionAcc[stg][sex] = p.perceptionAcc;
}

trfrPerceptionParams Species::getSpPerception(const short stg, const short sex) {
	trfrPerceptionParams p; // default 0.0
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes)
		p.perceptionAcc = perceptionAcc[stg][sex];
	return p;
}

void Species::setPerceptionRules(const trfrPerceptionRules r) {
	if (r.maxRejections < 1)
		throw invalid_argument("MaxRejections (" + to_string(r.maxRejections)
			+ ") must be >= 1.");
	perceptRules = r; // transferFile: the maps are checked in updateTransferMax()
}

trfrPerceptionRules Species::getPerceptionRules(void) { return perceptRules; }

bool Species::usesPerception(void) {
	for (int i = 0; i < gMaxNbStages; i++)
		for (int j = 0; j < gMaxNbSexes; j++)
			if (perceptionAcc[i][j] > 0.0f) return true;
	return false;
}

// Maximum transfer value T in the current landscape, used for w_max = 1 - a_s (1 - T_max).
// Any value >= the true maximum gives exact sampling; the true maximum gives the fewest
// rejections (and fallbacks). Habitat codes / % cover: T is normalised by max K, so T_max = 1
// (0 if no habitat has K > 0); habitat quality: highest quality in the landscape / 100;
// transfer map: highest value of the map over all landscape cells.
// Called once after the landscape is set up and after each landscape change.
void Species::updateTransferMax(Landscape* pLandscape, const short landIx) {
	landParams ppLand = pLandscape->getLandParams();
	if (perceptRules.transferFile) {
		if (!pLandscape->hasTransferMap(landIx))
			throw runtime_error("Weighted kernel: no transfer map for landscape " + to_string(landIx) + ".");
		transferMax = pLandscape->getMaxTransfer(landIx);
	}
	else if (ppLand.rasterType == 2)
		transferMax = pLandscape->getMaxHabitatQuality(landIx) / 100.0f;
	else
		transferMax = (getMaxK() > 0.0f) ? 1.0f : 0.0f;
	if (transferMax < 0.0f) transferMax = 0.0f;
	if (transferMax > 1.0f) transferMax = 1.0f;
}

float Species::getTransferMax(void) { return transferMax; }

// Effective cap on attempts per jump of the weighted kernel: the number of cells within the
// 75 % quantile of the (negative exponential) kernel, n75 = ceil(pi * r75^2) with
// r75 = meandist * ln(4) in cells, limited by MaxRejections; at least 1
int Species::kernelAttemptCap(const double meanDistCells) {
	const double r75 = meanDistCells * log(4.0);
	const double n75 = ceil(PI * r75 * r75);
	int cap = perceptRules.maxRejections;
	if (n75 < (double)cap) cap = (int)n75;
	return (cap < 1) ? 1 : cap;
}

void Species::incrKernelFallback(void) { kernelFallbacks++; }
long Species::getKernelFallbacks(void) { return kernelFallbacks.load(); }
void Species::resetKernelFallbacks(void) { kernelFallbacks = 0; }

float Species::getPerceptionDist(void) { return perceptionDist; }
float Species::getTransferRef(void) { return transferRef; }

void Species::setMortParams(const trfrMortParams m) {
	if (m.fixedMort >= 0.0 && m.fixedMort <= 1.0) fixedMort = m.fixedMort;
	mortAlpha = m.mortAlpha;
	mortBeta = m.mortBeta;
}

trfrMortParams Species::getMortParams(void) {
	trfrMortParams m;
	m.fixedMort = fixedMort; m.mortAlpha = mortAlpha; m.mortBeta = mortBeta;
	return m;
}

void Species::setSpMovtTraits(const trfrMovtParams m) {
	if (m.pr >= 1) pr = m.pr;
	if (m.prMethod >= 1 && m.prMethod <= 3) prMethod = m.prMethod;
	if (m.memSize >= 1 && m.memSize <= 14) memSize = m.memSize;
	if (m.goalType >= 0 && m.goalType <= 2) goalType = m.goalType;
	if (m.dp >= 1.0) dp = m.dp;
	if (m.gb >= 1.0) gb = m.gb;
	if (m.alphaDB > 0.0) alphaDB = m.alphaDB;
	if (m.betaDB > 0) betaDB = m.betaDB;
	if (m.stepMort >= 0.0 && m.stepMort <= 1.0) stepMort = m.stepMort;
	if (m.stepLength > 0.0) stepLength = m.stepLength;
	if (m.rho > 0.0 && m.rho <= 1.0) rho = m.rho;
	straightenPath = m.straightenPath;
}

trfrMovtParams Species::getSpMovtTraits(void) {
	trfrMovtParams m;
	m.pr = pr; m.prMethod = prMethod; m.memSize = memSize; m.goalType = goalType;
	m.dp = dp; m.gb = gb; m.alphaDB = alphaDB;  m.betaDB = betaDB;
	m.stepMort = stepMort; m.stepLength = stepLength; m.rho = rho;
	m.straightenPath = straightenPath;
	return m;
}

trfrCRWTraits Species::getSpCRWTraits(void) {
	trfrCRWTraits m;
	m.stepMort = stepMort; m.stepLength = stepLength; m.rho = rho;
	m.straightenPath = straightenPath;
	return m;
}

trfrSMSTraits Species::getSpSMSTraits(void) {
	trfrSMSTraits m;
	m.pr = pr; m.prMethod = prMethod; m.memSize = memSize; m.goalType = goalType;
	m.dp = dp; m.gb = gb; m.alphaDB = alphaDB;  m.betaDB = betaDB; m.stepMort = stepMort;
	m.straightenPath = straightenPath;
	return m;
}

short Species::getMovtHabDim() { return habDimTrfr; }

void Species::createHabCostMort(short nhab) {
	if (nhab >= 0) {
		habDimTrfr = nhab;
		if (habCost != 0 || habStepMort != 0) deleteHabCostMort();
		habCost = new int[nhab];
		habStepMort = new double[nhab];
		for (int i = 0; i < nhab; i++) {
			habCost[i] = 1; habStepMort[i] = 0.0;
		}
	}
}

void Species::setHabCost(short hab, int cost) {
	if (hab >= 0 && hab < habDimTrfr) {
		if (cost >= 1) habCost[hab] = cost;
	}
}

void Species::setHabMort(short hab, double mort) {
	if (hab < 0 || hab >= habDimTrfr) return;
	// a value outside the allowed range used to be ignored silently, leaving the default 0
	// (e.g. 1.0 for a lethal habitat became harmless); RangeShiftR validates this beforehand.
	// 1.0 is allowed: a lethal habitat (e.g. a barrier) that kills every individual stepping into it
	if (mort < 0.0 || mort > 1.0)
		throw invalid_argument("Per-step mortality for habitat " + to_string(hab)
			+ " (" + to_string(mort) + ") must be within [0, 1].");
	habStepMort[hab] = mort;
}

int Species::getHabCost(short hab) {
	int cost = 0;
	if (hab >= 0 && hab < habDimTrfr) cost = habCost[hab];
	return cost;
}

double Species::getHabMort(short hab) {
	double pmort = 0.0;
	if (hab >= 0 && hab < habDimTrfr) pmort = habStepMort[hab];
	return pmort;
}

void Species::deleteHabCostMort(void) {
	if (habCost != 0) {
		delete[] habCost; habCost = 0;
	}
	if (habStepMort != 0) {
		delete[] habStepMort; habStepMort = 0;
	}
}

//---------------------------------------------------------------------------

// Settlement functions

void Species::setSettle(const settleType s) {
	stgDepSett = s.stgDep; sexDepSett = s.sexDep; indVarSett = s.indVar;
}

settleType Species::getSettle(void) {
	settleType s;
	s.stgDep = stgDepSett; s.sexDep = sexDepSett; s.indVar = indVarSett;
	return s;
}

void Species::setSettRules(const short stg, const short sex, const settleRules s) {
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes) {
		densDepSett[stg][sex] = s.densDep; wait[stg][sex] = s.wait;
		go2nbrLocn[stg][sex] = s.go2nbrLocn; findMate[stg][sex] = s.findMate;
	}
}

settleRules Species::getSettRules(short stg, short sex) {
	settleRules s;
	s.densDep = false;
	s.findMate = false;
	s.go2nbrLocn = false;
	s.wait = false;
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes) {
		s.densDep = densDepSett[stg][sex]; s.wait = wait[stg][sex];
		s.go2nbrLocn = go2nbrLocn[stg][sex]; s.findMate = findMate[stg][sex];
	}
	return s;
}

void Species::setSteps(const short stg, const short sex, const settleSteps s) {
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes) {
		if (s.maxStepsYr >= 1) maxStepsYr[stg][sex] = s.maxStepsYr;
		else maxStepsYr[stg][sex] = 99999999;
		if (s.minSteps >= 0) minSteps[stg][sex] = s.minSteps;
		else minSteps[stg][sex] = 0;
		if (s.maxSteps >= 1) maxSteps[stg][sex] = s.maxSteps;
		else maxSteps[stg][sex] = 99999999;
	}
}

settleSteps Species::getSteps(short stg, short sex) {
	settleSteps s;
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes) {
	    s.maxStepsYr = maxStepsYr[stg][sex];
	    s.minSteps = minSteps[stg][sex];
	    s.maxSteps = maxSteps[stg][sex];
	}
	else {
	    s.maxStepsYr = 99999999;
	    s.minSteps = 0;
	    s.maxSteps = 99999999;
	}
	return s;
}

void Species::setSpSettTraits(const short stg, const short sex, const settleTraits dd) {
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes) {
		if (dd.s0 > 0.0 && dd.s0 <= 1.0) s0[stg][sex] = dd.s0;
		alphaS[stg][sex] = dd.alpha; betaS[stg][sex] = dd.beta;
	}
}

settleTraits Species::getSpSettTraits(short stg, short sex) {
	settleTraits dd;
	if (stg >= 0 && stg < gMaxNbStages && sex >= 0 && sex < gMaxNbSexes) {
		dd.s0 = s0[stg][sex]; dd.alpha = alphaS[stg][sex]; dd.beta = betaS[stg][sex];
	}
	else { dd.s0 = 1.0; dd.alpha = dd.beta = 0.0; }
	return dd;
}

void Species::setGeneticParameters(const std::set<int>& chromosomeEnds, const int genomeSize, const float recombinationRate,
	const std::set<int>& samplePatchList, const string nIndsToSample, const std::set<int>& stagesToSampleFrom, int nPatchesToSampleFrom)
{
	this->genomeSize = genomeSize;
	this->chromosomeEnds = chromosomeEnds;
	this->recombinationRate = recombinationRate;
	this->samplePatchList = samplePatchList;
	this->nPatchesToSample = nPatchesToSampleFrom;
	this->nIndsToSample = nIndsToSample;
	this->stagesToSampleFrom = stagesToSampleFrom;
}

// only called for cell based landscape
void Species::setSamplePatchList(const set<int>& samplePatchList) {
	this->samplePatchList = samplePatchList;
}

//---------------------------------------------------------------------------
//---------------------------------------------------------------------------
//---------------------------------------------------------------------------

#ifdef UNIT_TESTS
// For testing purposes only

Species* createDefaultSpecies() {
	short repType = 0;
	short repSeasons = 1;
	bool stagestruct = false;
	int nStages = 2;
	bool usesMovtProc = false;
	short movtType = 1;
	Species* pSpecies = new Species(repType, repSeasons, stagestruct, nStages, usesMovtProc, movtType);
	return pSpecies;
}

// Set kernel parameters, but ignore constraints on values
// Used to test dispersal with values < resolution
void Species::overrideKernels(const short stg, const short sex,
	const trfrKernelParams k)
{
	meanDist1[stg][sex] = k.meanDist1;
	meanDist2[stg][sex] = k.meanDist2;
	probKern1[stg][sex] = k.probKern1;
}

// Set the inactive perception extension (perceptual distance PR, transfer reference T_ref);
// not reachable from batch or RangeShiftR
void Species::overridePerceptionExtension(const float pr, const float tRef) {
	perceptionDist = pr;
	transferRef = tRef;
}

demogrParams createDefaultHaploidDemogrParams() {
	demogrParams d;
	d.repType = 0;
	d.repSeasons = 1;
	d.stageStruct = false;
	d.propMales = 0.0;
	d.harem = 1.0;
	d.bc = 1.0;
	d.lambda = 2.0;
	d.fecSD = -1.0; // using poisson distribution
	d.maxOffspring = -1; // no upper limit
	return d;
}

demogrParams createDefaultDiploidDemogrParams() {
	demogrParams d;
	d.repType = 1;
	d.repSeasons = 1;
	d.stageStruct = false;
	d.propMales = 0.5;
	d.harem = 1.0;
	d.bc = 1.0;
	d.lambda = 2.0;
	d.fecSD = -1.0; // using poisson distribution
	d.maxOffspring = -1; // no upper limit
	return d;
}

#endif // UNIT_TESTS
