#---------------------------------------------------------------------------
#
#	Copyright (C) 2020-2022 Anne-Kathleen Malchow, Greta Bocedi, Stephen C.F. Palmer, Justin M.J. Travis, Damaris Zurell
#
#	This file is part of RangeShiftR.
#
#	RangeShiftR is free software: you can redistribute it and/or modify
#	it under the terms of the GNU General Public License as published by
#	the Free Software Foundation, either version 3 of the License, or
#	(at your option) any later version.
#
#	RangeShiftR is distributed in the hope that it will be useful,
#	but WITHOUT ANY WARRANTY; without even the implied warranty of
#	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
#	GNU General Public License for more details.
#
#	You should have received a copy of the GNU General Public License
#	along with RangeShiftR. If not, see <https://www.gnu.org/licenses/>.
#
#----------------------------------------------------------------------------



#### PARAMETER MASTER CLASS ####

#' @include class_ControlParams.R
#' @include class_SimulationParams.R
#' @include class_LandParams.R
#' @include class_DemogParams.R
#' @include class_DispersalParams.R
#' @include class_GeneticsParams.R
#' @include class_InitialisationParams.R
#' @include class_ManagementParams.R
RSparams <- setClass("RSparams", slots = c(control = "ControlParams",
                                           simul = "SimulationParams",
                                           land = "LandParams",
                                           demog = "DemogParams",
                                           dispersal = "DispersalParams",
                                           gene = "GeneticsParams",
                                           management = "ManagementParams",
                                           init = "InitialisationParams")
)
setValidity("RSparams", function(object) {
    msg <- NULL
    #CONTROL
    validObject(object@control)
    #SIMULATION
    validObject(object@simul)
    if (object@control@patchmodel) {
        if (object@simul@Gradient) {
            msg <- c(msg, "Environmental gradients are not implemented for patch-based models!")
        }
        if (object@simul@LocalExt) {
            msg <- c(msg, "Local extinction is not implemented for patch-based models!")
        }
        if (object@simul@EnvStoch==2) {
            msg <- c(msg, "Local environmental stochasticity (EnvStoch=2) is not implemented for patch-based models!")
        }
        if (object@simul@OutIntTraitRow) { # or rather both:  (object@simul@OutIntTraitCell || object@simul@OutIntTraitRow) ???
            msg <- c(msg, "Traits output by row is only applicable for a cell-based model!")
        }
    }
    else {
        if (object@simul@OutIntConn) {
            msg <- c(msg, " Connectivity output is only applicable for a patch-based model!")
        }
    }
    if (object@simul@EnvStochType==1) {
        if (object@control@landtype==0 || object@control@landtype==2) {
            msg <- c(msg, "Environmental stochasticity in carrying capacity (EnvStochType=1) is implemented for artificial landscapes only!")
        }
    }
    if (object@simul@OutIntTraitCell || object@simul@OutIntTraitRow) {
        if (!object@dispersal@Emigration@IndVar && !object@dispersal@Transfer@IndVar && !object@dispersal@Settlement@IndVar) {
            msg <- c(msg, "Traits output is only applicable for a model with inter-individual variability in (at least one) dispersal trait(s)!")
        }
    }
    if (class(object@dispersal@Transfer)[1] != "StochMove"){
        if (object@simul@OutIntPaths) {
            msg <- c(msg, "SMS paths output is only applicable for a model with the SMS transfer method!")
        }
        if (object@simul@SMSHeatMap){
            msg <- c(msg, "SMS heat map output is only applicable for a model with the SMS transfer method!")
        }
    }
    #LAND
    validObject(object@land)
    if (any(object@control@landtype==c(0,2))){
        if (any(object@land@DynamicLandYears >= object@simul@Years)) { # years are numbered 0 .. Years-1
            warning(paste0("ImportedLandscape(): Dynamic landscape contains years that exceed the simulated years (0 to ", object@simul@Years - 1,
                           "), so that some land changes will not apply."), call. = FALSE)
        }
        if (!is.null(object@land@CostsFile[1]) || length(object@land@CostsMatrix)>0) { # for threadsafe: length(object@land@CostsFile)>0
            if (class(object@dispersal@Transfer)[1] == "StochMove") {
                if (!(object@dispersal@Transfer@Costs[1] %in% c("file", "matrix"))) {
                    warning("ImportedLandscape(): Landscape module contains SMS cost layers, but SMS module does not use them.", call. = FALSE)
                }
            }
            else{
                warning("ImportedLandscape(): Landscape module contains SMS cost layers, but Transfer module does not use SMS().", call. = FALSE)
            }
        }
    }
    #DEMOGRAPHY
    validObject(object@demog)
    if (object@control@landtype == 2L){ # habitat quality
        if (is(object@demog@StageStruct, "StagesParams")) { # class name of StageStructure() objects
            varydemogixs <- (length(object@demog@StageStruct@FecLayer)+length(object@demog@StageStruct@DevLayer)+length(object@demog@StageStruct@SurvLayer)>0)
            varydemoglyr <- (length(object@land@demogScaleLayersMatrix)>0 || length(object@land@demogScaleLayersFile)>0)
            if(varydemogixs & !varydemoglyr){
                msg <- c(msg, "RSsim(): If FecLayer, DevLayer and/or SurvLayer are used, the demographic scaling layers must be given in ImportedLandscape.")
            }
            if(varydemoglyr & !varydemogixs){
                msg <- c(msg, "RSsim(): If deographic scaling layers are given, the demographic rates they correspond to must be defined with FecLayer, DevLayer and/or SurvLayer in StageStructure().")
            }
            if(varydemoglyr & varydemogixs){
                if ((length(object@demog@StageStruct@FecLayer) + length(object@demog@StageStruct@DevLayer) + length(object@demog@StageStruct@SurvLayer)) > 0 ){ # spatially varying demographic rates
                    ixs <- c(object@demog@StageStruct@FecLayer,object@demog@StageStruct@DevLayer,object@demog@StageStruct@SurvLayer)
                    ixs[is.na(ixs)] <- -9
                    if ( any( ixs > object@land@nrDemogScaleLayers )){
                        msg <- c(msg, "StageStructure(): Entries of FecLayer, DevLayer and SurvLayer must not exceed the number of layers in demogScaleLayers (of ImportedLandscape) !")
                    }
                }
            }
        }
    }

    #DISPERSAL
    validObject(object@dispersal)
    ## Emigration: check dimensions and values of EmigProb and EmigStage:
    # check StageDep and SexDep but only if IndVar is false
    dim_ok = TRUE
    if (!object@dispersal@Emigration@IndVar){
        if (object@dispersal@Emigration@StageDep) {
            if (object@control@stagestruct) {
                rows = object@control@stages
                offset = 1
                if (object@dispersal@Emigration@IndVar) {
                    if (anyNA(object@dispersal@Emigration@EmigStage) || length(object@dispersal@Emigration@EmigStage)!=1) {
                        msg <- c(msg, "Emigration(): EmigStage (exactly 1) must be set!")
                    }
                    else {
                        if (object@dispersal@Emigration@EmigStage<0 || object@dispersal@Emigration@EmigStage>rows) {
                            msg <- c(msg, "Emigration(): EmigStage must be within [0, #stages]!")
                        }
                    }
                }
            }
            else {
                dim_ok = FALSE
                msg <- c(msg, "Emigration can only be stage-dependent in a stage-structured model (StageStruct = StageStructure()) !")
            }
        }
        else {
            rows = 1
            offset = 0
        }
        if (object@dispersal@Emigration@SexDep) {
            if (object@control@reproductn) {
                rows = 2*rows
                offset = 1+offset
            }
            else {
                dim_ok = FALSE
                msg <- c(msg, "Emigration can only be sex-dependent in a sexually explicit model (ReproductionType = {1,2}) !")
            }
        }
        # check dimensions of EmigProb
        if (dim_ok) {
            if (object@dispersal@Emigration@DensDep) {
                cols = 3
            }
            else {
                cols = 1
            }
            if (object@dispersal@Emigration@IndVar) {
                cols = 1
                rows = 1
                offset = 0
            }
            if (dim(object@dispersal@Emigration@EmigProb)[1]!=rows) {
                dim_ok = FALSE
                msg <- c(msg, paste0("Matrix of emigration probability traits (EmigProb) must have ", rows ," rows (with the current settings)!"))
            }
            if (dim(object@dispersal@Emigration@EmigProb)[2]!=(offset+cols)) {
                dim_ok = FALSE
                msg <- c(msg, paste0("Matrix of emigration probability traits (EmigProb) must have ", (offset+cols) ," columns (with the current settings)!"))
            }
        }
        if (dim_ok) {
            # check stage column of EmigProb
            if (object@dispersal@Emigration@StageDep) {
                if(any(object@dispersal@Emigration@EmigProb[,1]%%1!=0)){
                    msg <- c(msg, "First column of emigration probability traits matrix (EmigProb) must contain the stage numbers (but non-integer number(s) found)!")
                }
                else {
                    if(any(object@dispersal@Emigration@EmigProb[,1]<0 | object@dispersal@Emigration@EmigProb[,1]>object@control@stages)){
                        msg <- c(msg, "First column of emigration probability traits matrix (EmigProb) must contain the stage numbers (found <0 or >#stages)!")
                    }
                    else{
                        if(length(unique(object@dispersal@Emigration@EmigProb[,1])) != object@control@stages){
                            msg <- c(msg, "First column of emigration probability traits matrix (EmigProb) must contain the stage numbers (but found incorrect stage numbers)!")
                        }
                    }
                }
            }
            # check sex column of EmigProb
            if (object@dispersal@Emigration@SexDep) {
                if(any( !object@dispersal@Emigration@EmigProb[,offset] %in% c(0,1) )){
                    msg <- c(msg, paste0(offset,". column of emigration probability traits matrix (EmigProb) must contain the sex numbers (0 for female, 1 for male)!"))
                }
                else {
                    if (object@dispersal@Emigration@StageDep) {
                        comb_ok = TRUE
                        for(i in 0:(object@control@stages-1)) {
                            if (length(unique(object@dispersal@Emigration@EmigProb[object@dispersal@Emigration@EmigProb[,1]==i, offset])) != 2) {
                                comb_ok = FALSE
                            }
                        }
                        if (!comb_ok) {
                            dim_ok = FALSE
                            msg <- c(msg, "The emigration probability traits matrix (EmigProb) must contain exactly one row for each stage (1. column) and sex (2. column) combination!")
                        }
                    }
                    else {
                        if (length(unique(object@dispersal@Emigration@EmigProb[, offset])) != 2) {
                            dim_ok = FALSE
                            msg <- c(msg, "The emigration probability traits matrix (EmigProb) must contain exactly one row for each sex (1. column)!")
                        }
                    }
                }
            }
        }
    }

    if (dim_ok) {
        # check value columns of EmigProb
        if (!object@dispersal@Emigration@IndVar) {
            if (object@dispersal@Emigration@DensDep) {
                if(any(object@dispersal@Emigration@EmigProb[,(offset+1)]<0 | object@dispersal@Emigration@EmigProb[,(offset+1)]>1)){
                    msg <- c(msg, paste0("Column ", (offset+1), " of emigration traits matrix (EmigProb) must contain the maximum emigration probability D0, with values in the closed inerval [0,1] !"))
                }
                #// NB alpha and beta may take any value
            }
            else {
                if(any(object@dispersal@Emigration@EmigProb[,(offset+1)]<0 | object@dispersal@Emigration@EmigProb[,(offset+1)]>1)){
                    msg <- c(msg, paste0("Column ", (offset+1), " of emigration traits matrix (EmigProb) must contain the constant emigration probability d, with values in the closed inerval [0,1] !"))
                }
            }
        }
    }
    ## Transfer maps of the weighted dispersal kernel (ImportedLandscape)
    if (class(object@land)[1] == "ImportedLandscape") {
        if ((length(object@land@TransferFile) > 0 || length(object@land@TransferMatrix) > 0) &&
            class(object@dispersal@Transfer)[1] != "DispersalKernel") {
            msg <- c(msg, "ImportedLandscape(): TransferFile / TransferMatrix can only be used with a DispersalKernel transfer!")
        }
    }
    ## Transfer / DispersalKernel:
    # check StageDep and SexDep
    dim_ok = TRUE
    if (class(object@dispersal@Transfer)[1] == "DispersalKernel") {
        if (object@control@transfer != 0) {
            msg <- c(msg, "DispersalKernel(): Something went wrong adding a DispersalKernel to the Parameter Master!")
        }
        else {
            if (object@dispersal@Transfer@StageDep) {
                if (object@control@stagestruct) {
                    rows = object@control@stages
                    offset = 1
                }
                else {
                    dim_ok = FALSE
                    msg <- c(msg, "Transfer (DispersalKernel) can only be stage-dependent in a stage-structured model (use Demography(StageStruct = StageStructure()) ) !")
                }
            }
            else {
                rows = 1
                offset = 0
            }
            if (object@dispersal@Transfer@SexDep) {
                if (object@control@reproductn) {
                    rows = 2*rows
                    offset = 1+offset
                }
                else {
                    dim_ok = FALSE
                    msg <- c(msg, "Transfer (DispersalKernel) can only be sex-dependent in a sexually explicit model (ReproductionType = {1,2}) !")
                }
            }
            if (dim_ok) {
                if (object@dispersal@Transfer@DoubleKernel) {
                    cols = 3
                }
                else {
                    cols = 1
                }
                if (!object@dispersal@Transfer@IndVar) {
                    if (dim(object@dispersal@Transfer@Distances)[1]!=rows) {
                        dim_ok = FALSE
                        msg <- c(msg, paste0("Matrix of dispersal kernel traits (Distances) must have ", rows ," rows (with the current settings)!"))
                    }
                    if (dim(object@dispersal@Transfer@Distances)[2]!=(offset+cols)) {
                        dim_ok = FALSE
                        msg <- c(msg, paste0("Matrix of dispersal kernel traits (Distances) must have ", (offset+cols) ," columns (with the current settings)!"))
                    }
                }
            }
            if(!object@dispersal@Transfer@IndVar){
                if (dim_ok) {
                # check stage column of Distances matrix
                if (object@dispersal@Transfer@StageDep) {
                    if(any(object@dispersal@Transfer@Distances[,1]%%1!=0)){
                        msg <- c(msg, "First column of dispersal kernel traits (Distances) matrix must contain the stage numbers (but non-integer number(s) found)!")
                    }
                    else {
                        if(any(object@dispersal@Transfer@Distances[,1]<0 | object@dispersal@Transfer@Distances[,1]>object@control@stages)){
                            msg <- c(msg, "First column of dispersal kernel traits (Distances) matrix must contain the stage numbers (found <0 or >#stages)!")
                        }
                        else{
                            if(length(unique(object@dispersal@Transfer@Distances[,1])) != object@control@stages){
                                msg <- c(msg, "First column of dispersal kernel traits (Distances) matrix must contain the stage numbers (but found incorrect stage numbers)!")
                            }
                        }
                    }
                }
                if (object@dispersal@Transfer@SexDep) {
                    # check sex column of Distances matrix
                    if(any( !object@dispersal@Transfer@Distances[,offset] %in% c(0,1) )){
                        msg <- c(msg, paste0(offset,". column of dispersal kernel traits (Distances) matrix must contain the sex numbers (0 for female, 1 for male)!"))
                    }
                    else {
                        if (object@dispersal@Transfer@StageDep) {
                            comb_ok = TRUE
                            for(i in 0:(object@control@stages-1)) {
                                if (length(unique(object@dispersal@Transfer@Distances[object@dispersal@Transfer@Distances[,1]==i, offset])) != 2) {
                                    comb_ok = FALSE
                                }
                            }
                            if (!comb_ok) {
                                dim_ok = FALSE
                                msg <- c(msg, "The dispersal kernel traits (Distances) matrix must contain exactly one row for each stage (1. column) and sex (2. column) combination!")
                            }
                        }
                        else {
                            if (length(unique(object@dispersal@Transfer@Distances[, offset])) != 2) {
                                dim_ok = FALSE
                                msg <- c(msg, "The emigration dispersal kernel traits (Distances) matrix must contain exactly one row for each sex (1. column) !")
                            }
                        }
                    }
                }
            }
                if (dim_ok) {
                # check value columns of Distances matrix
                if (object@dispersal@Emigration@UseFullKern) {
                    resol = 0.0000000000001
                }
                else {
                    resol = object@control@resolution
                }
                if (object@dispersal@Transfer@DoubleKernel) {
                    if(any(object@dispersal@Transfer@Distances[,(offset+1):(offset+2)]<resol)){
                        msg <- c(msg, paste0("Columns ", (offset+1), " and ", (offset+2), " of dispersal kernel traits (Distances) matrix must contain the two mean distance \u03b41 and \u03b42, with values >= ", (resol), " (=landscape resolution (unless UseFullKernel=TRUE)) !"))
                    }
                    if(any(object@dispersal@Transfer@Distances[,(offset+3)]<=0 | object@dispersal@Transfer@Distances[,(offset+3)]>=1)) {
                        msg <- c(msg, paste0("Column ", (offset+3), " of dispersal kernel traits (Distances) matrix must contain the probability p of using kernel 1, with values in the open interval (0,1) !"))
                    }
                }
                else{
                    if(any(object@dispersal@Transfer@Distances[,(offset+1)]<resol)){
                        msg <- c(msg, paste0("Column ", (offset+1), " of dispersal kernel traits (Distances) matrix must contain the mean distance \u03b4, with values >= ", (resol), " (=landscape resolution (unless UseFullKernel=TRUE)) !"))
                    }
                }
            }
            }
            # weighted kernel: perception accuracy matrix (a single value applies to all stages/sexes)
            pa <- as.matrix(object@dispersal@Transfer@PerceptionAcc)
            if (dim_ok && length(pa) > 1) {
                if (nrow(pa) != rows || ncol(pa) != (offset+1)) {
                    msg <- c(msg, paste0("PerceptionAcc must be a single value or a matrix with ", rows, " rows and ", (offset+1), " columns (with the current settings)!"))
                }
                else {
                    if (object@dispersal@Transfer@StageDep) {
                        if (any(pa[,1]%%1!=0) || any(pa[,1]<0 | pa[,1]>=object@control@stages) || length(unique(pa[,1])) != object@control@stages) {
                            msg <- c(msg, "First column of PerceptionAcc must contain the stage numbers (one row per stage)!")
                        }
                    }
                    if (object@dispersal@Transfer@SexDep) {
                        if (any(!pa[,offset] %in% c(0,1))) {
                            msg <- c(msg, paste0(offset, ". column of PerceptionAcc must contain the sex numbers (0 for female, 1 for male)!"))
                        }
                        else {
                            if (object@dispersal@Transfer@StageDep) {
                                if (nrow(unique(pa[, 1:2, drop = FALSE])) != rows) {
                                    msg <- c(msg, "PerceptionAcc must contain exactly one row for each stage (1. column) and sex (2. column) combination!")
                                }
                            }
                            else {
                                if (length(unique(pa[, offset])) != 2) {
                                    msg <- c(msg, "PerceptionAcc must contain exactly one row for each sex (1. column)!")
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    ## Transfer / StochMove:
    if (class(object@dispersal@Transfer)[1] == "StochMove") {
        if (object@control@transfer != 1) {
            msg <- c(msg, "SMS(): Something went wrong adding a SMS Transfer method to the Parameter Master!")
        }
        else {
            # check transfer cost parameters
            if (object@control@landtype==0) { # imported land with habitat codes
                if (!any(length(object@dispersal@Transfer@StepMort) == c(1,object@control@maxNhab) )) {
                    msg <- c(msg, "SMS(): Per-step mortality probability must have either 1 or Nhabitat entries for an imported landscape with habitat codes!")
                }
                if (class(object@dispersal@Transfer@Costs)=="numeric") {
                    if (length(object@dispersal@Transfer@Costs) != object@control@maxNhab) {
                        msg <- c(msg, "SMS(): Costs must have Nhabitat entries for an imported landscape with habitat codes!")
                    }
                }
                if (class(object@dispersal@Transfer@Costs)=="character") {
                    if (object@dispersal@Transfer@Costs %in% c("file", "matrix")) {
                        if (is.null(object@land@CostsFile[1]) && length(object@land@CostsMatrix)==0) { # for threadsafe: length(object@land@CostsFile)==0
                            msg <- c(msg, "SMS(): No cost map filenames  or  list of matrices found in the landscape module!")
                        }
                    }
                    else{
                        msg <- c(msg, "SMS(): Costs has a wrong format! Must be either numeric or the keyword \"file\".")
                    }
                }
            }
            else {
                if (object@control@landtype==2) { # imported land with habitat quality
                    if (length(object@dispersal@Transfer@StepMort)!=1) {
                        msg <- c(msg, "SMS(): Per-step mortality probability must be a constant for an imported habitat percentage landscape!")
                    }
                    if (class(object@dispersal@Transfer@Costs)=="character") {
                        if (object@dispersal@Transfer@Costs %in% c("file", "matrix")) {
                            if (is.null(object@land@CostsFile[1]) && length(object@land@CostsMatrix)==0) { # threadsafe: length(object@land@CostsFile)==0
                                msg <- c(msg, "SMS(): No cost map filenames or  list of matrices found in the landscape module!")
                            }
                        }
                        else{
                            msg <- c(msg, "SMS(): Costs has a wrong format! Must be either numeric or the keyword \"file\" or \"matrix\".")
                        }
                    }
                    else{
                        msg <- c(msg, "SMS(): Costs must be imported from a raster map for an imported habitat percentage landscape!")
                    }
                }
                else {
                    if (object@control@landtype==9) { # artificial landscape
                        if (!any(length(object@dispersal@Transfer@StepMort) == c(1,2)) ) {
                            msg <- c(msg, "SMS(): Per-step mortality probability must have one or two (i.e. for matrix and habitat) entries for an artificial landscape!")
                        }
                        if (class(object@dispersal@Transfer@Costs)=="numeric") {
                            if (length(object@dispersal@Transfer@Costs) != 2) {
                                msg <- c(msg, "SMS(): Costs must have two entries (i.e. for matrix and habitat) for an artificial landscape!")
                            }
                            else {
                                if (class(object@dispersal@Transfer@Costs)=="character") {
                                    msg <- c(msg, "SMS(): Costs can not be imported from a raster map for an artificial landscape!")
                                }
                            }
                        }
                    }
                    else { # no valid land code
                        msg <- c(msg, "SMS(): Something went wrong adding a SMS Transfer method to the Parameter Master: No valid landscape code.")
                    }
                }
            }
            if(length(object@dispersal@Transfer@CostMap)==0) {
                msg <- c(msg, "SMS(): Something went wrong adding a SMS Transfer method to the Parameter Master: No set CostMap switch.")
            }
            else{
                if(object@dispersal@Transfer@CostMap){
                    if(!(object@dispersal@Transfer@Costs[1] %in% c("file", "matrix"))) {
                        msg <- c(msg, "SMS(): Something went wrong adding a SMS Transfer method to the Parameter Master: CostMap switch incorrect.")
                    }
                }
                else{
                    if(object@dispersal@Transfer@Costs[1] == "file") {
                        msg <- c(msg, "SMS(): Something went wrong adding a SMS Transfer method to the Parameter Master: CostMap switch incorrect.")
                    }

                }
            }
        }
    }
    ## Transfer / CorrRW:
    if (class(object@dispersal@Transfer)[1] == "CorrRW") {
        if (object@control@transfer != 2) {
            msg <- c(msg, "CorrRW(): Something went wrong adding a Correlated RW Transfer method to the Parameter Master!")
        }
    }

    ## Settlement:
    # check StageDep and SexDep
    dim_ok = TRUE
    rows = 0 # if no dependency, there are only single values
    if (object@dispersal@Settlement@StageDep) {
        if (object@control@stagestruct) {
            rows = object@control@stages
            offset = 1
        }
        else {
            dim_ok = FALSE
            msg <- c(msg, "Settlement can only be stage-dependent in a stage-structured model (StageStruct = StageStructure()) !")
        }
    }
    else {
        # rows = 1
        offset = 0
    }
    if (object@dispersal@Settlement@SexDep) {
        if (object@control@reproductn) {
            if (rows==0) rows=1
            rows = 2*rows
            offset = 1+offset
        }
        else {
            dim_ok = FALSE
            msg <- c(msg, "Settlement can only be sex-dependent in a sexually explicit model (ReproductionType = {1,2}) !")
            if (any(FindMate)){
                msg <- c(msg, "FindMate can only be TRUE in a sexually explicit model (ReproductionType = {1,2}) !")
            }
        }
    }
    #check dimensions and values of matrix Settle:
    # if there is some kind of dependency:
    if (rows != 0){
    if (dim_ok && !object@dispersal@Settlement@IndVar) {
        if (object@dispersal@Settlement@DensDep) {
            cols = 3
        }
        else {
                if (object@control@transfer) cols = 0 # movement process -> not needed
                    else  cols = 1 # dispersal kernel -> settle code needed
        }
        if (object@dispersal@Settlement@DensDep) {
            if (dim(object@dispersal@Settlement@Settle)[1]!=rows) {
                dim_ok = FALSE
                msg <- c(msg, paste0("Matrix of Settlement traits (Settle) must have ", rows ," rows (with the current settings)!"))
            }
        }
        if((offset+cols) == 0){
            if (any(dim(object@dispersal@Settlement@Settle)!=c(1,1) )) {
                warning("Matrix of Settlement traits is not needed with the current settings and will be ignored.")
            }
        }
        else{
            if (!object@dispersal@Settlement@DensDep & object@control@transfer) { # if it is still sex or stage dependent, offset is >0, but Settle is not needed
                if (any(dim(object@dispersal@Settlement@Settle)!=c(1,1) )) {
                    warning("Matrix of Settlement traits is not needed with the current settings and will be ignored.")
                }
            } else {
                if (dim(object@dispersal@Settlement@Settle)[2]!=(offset+cols)) {
                    dim_ok = FALSE
                    msg <- c(msg, paste0("Matrix of Settlement traits (Settle) must have ", (offset+cols) ," columns (with the current settings)!"))
                }
            }

        }
    }
    if (dim_ok && !object@dispersal@Settlement@IndVar) {
        # check stage and sex column of Settle if it is not a movement process model OR if movement process model is density-dependent (otherwise, settlement parameters are not needed and thus not checked):
        if(object@dispersal@Settlement@DensDep || !object@control@transfer){
            if (object@dispersal@Settlement@StageDep) {
                if(any(object@dispersal@Settlement@Settle[,1]%%1!=0)){
                    msg <- c(msg, "First column of Settlement traits matrix (Settle) must contain the stage numbers (but non-integer number(s) found)!")
                }
                else {
                    if(any(object@dispersal@Settlement@Settle[,1]<0 | object@dispersal@Settlement@Settle[,1]>object@control@stages)){
                        msg <- c(msg, "First column of Settlement traits matrix (Settle) must contain the stage numbers (found <0 or >#stages)!")
                    }
                    else{
                        if(length(unique(object@dispersal@Settlement@Settle[,1])) != object@control@stages){
                            msg <- c(msg, "First column of Settlement traits matrix (Settle) must contain the stage numbers (but found incorrect stage numbers)!")
                        }
                    }
                }
            }
            # check sex column of Settle
            if (object@dispersal@Settlement@SexDep) {
                if(!all(object@dispersal@Settlement@Settle[,offset] %in% c(0,1))){
                    msg <- c(msg, paste0(offset,". column of Settlement traits matrix (Settle) must contain the sex numbers (0 for female, 1 for male)!"))
                }
                else {
                    if (object@dispersal@Settlement@StageDep) {
                        comb_ok = TRUE
                        for(i in 0:(object@control@stages-1)) {
                            if (length(unique(object@dispersal@Settlement@Settle[object@dispersal@Settlement@Settle[,1]==i, offset])) != 2) {
                                comb_ok = FALSE
                            }
                        }
                        if (!comb_ok) {
                            dim_ok = FALSE
                            msg <- c(msg, "The Settlement traits matrix (Settle) must contain exactly one row for each stage (1. column) and sex (2. column) combination!")
                        }
                    }
                    else {
                        if (length(unique(object@dispersal@Settlement@Settle[, offset])) != 2) {
                            dim_ok = FALSE
                            msg <- c(msg, "The Settlement traits matrix (Settle) must contain exactly one row for each sex (1. column)!")
                        }
                    }
                }
            }
        }
    }
    if (dim_ok) {
        if(!object@dispersal@Settlement@IndVar){
            # check value columns of Settle
            if (object@control@transfer) {          #if Movemodel:
                if (object@dispersal@Settlement@DensDep){ # and if density dependent
                    if(any(object@dispersal@Settlement@Settle[,(offset+1)]<=0 | object@dispersal@Settlement@Settle[,(offset+1)]>1)){
                        msg <- c(msg, paste0("Column ", (offset+1), " of settlement traits matrix (Settle) must contain the maximum settlement probability S0, with values in the half-open inerval (0,1] !"))
                    }
                    #// NB alpha and beta may take any value
                }
                #else {}  // no more columns required other than stage and sex if applicable
            }
            else {      # DispersalKernel
                if (object@control@stagestruct) {
                    if(!all(object@dispersal@Settlement@Settle[,(offset+1)] %in% c(0,1,2,3))){
                        msg <- c(msg, paste0("Column ", (offset+1), " of settlement traits matrix (Settle) must contain the settlement condition codes, with valid values: 0, 1, 2 or 3."))
                    }
                }
                else{
                    if(!all(object@dispersal@Settlement@Settle[,(offset+1)] %in% c(0,2))){
                        msg <- c(msg, paste0("Column ", (offset+1), " of settlement traits matrix (Settle) must contain the settlement condition codes; for a non-StageStructured population the only valid values are 0 and 2."))
                    }
                }
            }
        }

        #if Movemodel, check its additional parameters:
        if (object@control@transfer) {
            if (!is.null(nrow(object@dispersal@Settlement@MinSteps))){
                if (nrow(object@dispersal@Settlement@MinSteps)!= rows){
                        msg <- c(msg, paste0("Settlement(): MinSteps must have ", rows ," rows (with the current settings)!"))
                }
            }

            if (!is.null(nrow(object@dispersal@Settlement@MaxSteps))){
                if(nrow(object@dispersal@Settlement@MaxSteps) != rows ){
                        msg <- c(msg, paste0("Settlement(): MaxSteps must have ", rows ," rows (with the current settings)!"))
                }
            }
            # if (object@dispersal@Settlement@StageDep) {
                if (!is.null(nrow(object@dispersal@Settlement@MaxStepsYear))){
                    if(nrow(object@dispersal@Settlement@MaxStepsYear) != rows ){
                            msg <- c(msg, paste0("Settlement(): MaxStepsYear must have ", rows ," rows (with the current settings)!"))
                    }
                }
            # }
        }
        else { # DispersalKernel: MaxSteps limits the number of kernel jumps of waiting individuals
            if (!is.null(nrow(object@dispersal@Settlement@MaxSteps))){
                if(nrow(object@dispersal@Settlement@MaxSteps) != rows ){
                        msg <- c(msg, paste0("Settlement(): MaxSteps must have ", rows ," rows (with the current settings)!"))
                }
            }
        }

        # if sexual model, check FindMate
        if (object@control@reproductn) {
            if (!is.null(nrow(object@dispersal@Settlement@FindMate))){
                if(nrow(object@dispersal@Settlement@FindMate) != rows ){
                        msg <- c(msg, paste0("Settlement(): FindMate must have ", rows ," rows (with the current settings)!"))
                }
            }
        }
    }
    } else {
        if(object@dispersal@Settlement@DensDep && !object@dispersal@Settlement@IndVar){ # with IndVar, S0/alpha/beta come from SettlementTraits()
            rows = 1
            cols = 3
            if (dim(object@dispersal@Settlement@Settle)[1]!=rows) {
                dim_ok = FALSE
                msg <- c(msg, paste0("Matrix of Settlement traits (Settle) must have ", rows ," rows (with the current settings)!"))
            }
            if (dim(object@dispersal@Settlement@Settle)[2]!=(offset+cols)) {
                dim_ok = FALSE
                msg <- c(msg, paste0("Matrix of Settlement traits (Settle) must have ", (offset+cols) ," columns (with the current settings)!"))
            }
            if(any(object@dispersal@Settlement@Settle[,(offset+1)]<=0 | object@dispersal@Settlement@Settle[,(offset+1)]>1)){
                msg <- c(msg, paste0("Column ", (offset+1), " of settlement traits matrix (Settle) must contain the maximum settlement probability S0, with values in the half-open interval (0,1] !"))
            }
            #// NB alpha and beta may take any value
        } else {
            if(length(object@dispersal@Settlement@Settle) != 1) {
                dim_ok = FALSE
                msg <- c(msg, paste0("Settle must only have one value (with the current settings)!"))
            } else {
                if (object@control@transfer) {
                    # Settle not 0
                    if(object@dispersal@Settlement@Settle!=0){
                        msg <- c(msg, "Settle should not be defined for a movement process without density dependence!")
                    }
                } else {
                    if (object@control@stagestruct) {
                        if(!(object@dispersal@Settlement@Settle %in% c(0,1,2,3))){
                            msg <- c(msg, "Settle must contain the settlement condition codes, with valid values: 0, 1, 2 or 3.")
                        }
                    }
                    else{
                        if(!(object@dispersal@Settlement@Settle %in% c(0,2))){
                            msg <- c(msg, "Settle must contain the settlement condition codes; for a non-StageStructured population the only valid values are 0 and 2.")
                        }
                    }
                }
            }
        }
        # Settle, FindMate, MinSteps, MaxSteps, MaxStepsYear must be one single value

        if(object@control@transfer){
            if(any(c(length(object@dispersal@Settlement@MinSteps) != 1, length(object@dispersal@Settlement@MaxSteps) != 1, length(object@dispersal@Settlement@MaxStepsYear) != 1, length(object@dispersal@Settlement@FindMate) != 1))){
                msg <- c(msg, "MinSteps, MaxSteps, MaxStepsYear and FindMate must be a single value with the current settings.")
            }
        }
        else { # DispersalKernel
            if(length(object@dispersal@Settlement@MaxSteps) != 1){
                msg <- c(msg, "MaxSteps must be a single value with the current settings.")
            }
        }
    }


    #GENETICS
    validObject(object@gene)
    # Check if output is correct: Fstats should only be activated if neutral genetics is set
    if(object@gene@OutputGlobalFst || object@gene@OutputPairwiseFst){
        if(class(object@gene@Traits@Neutral)[1] != "NeutralTraitsParams"){
            msg <- c(msg, "FstatsWeirCockerham or PairwiseFst can only be activated if NeutralTraits is set!")
        }
    }

    if(class(object@gene@Traits@Neutral)[1] == "NeutralTraitsParams" && (!object@gene@OutputGlobalFst && !object@gene@OutputPairwiseFst)){
            msg <- c(msg, "If NeutralTraits are set, at least one of the neutral stats outputs (GlobalFst or PairwiseFst) must be true!")
    }

    # Dispersal Traits
    if(any(object@dispersal@Emigration@IndVar,object@dispersal@Transfer@IndVar,object@dispersal@Settlement@IndVar)) anyIndVar <- TRUE
    else anyIndVar <- FALSE
    ## Emigration: if IndVar is set, check if corresponding genetics module is set correctly
    if (object@dispersal@Emigration@IndVar) {
        if (class(object@gene@Traits@EmigrationGenes)[1]=="logical") {
            if (!object@gene@Traits@EmigrationGenes) {
                msg <- c(msg, 'Traits() and EmigrationGenes(): IndVar is set for Emigration, but EmigrationGenes() module is not set!')
            } else {
                msg <- c(msg, "EmigrationGenes must be an object of class \"EmigrationTraitsParams\" !")
            }
        } else if (class(object@gene@Traits@EmigrationGenes)[1]=="EmigrationTraitsParams"){
             # Determine matrix layout for all parameters according to sexdep and densdep
            if (object@dispersal@Emigration@DensDep) {
                # it should be 3 rows: E_D0, E_Alpha, E_beta
                nbrows <- 3
            } else {
                # it should be 1 row E_D0
                nbrows <- 1
            }
            if (object@dispersal@Emigration@SexDep) {
                nbrows = nbrows * 2 # it should be two rows
            }

            # Positions
            if(length(object@gene@Traits@EmigrationGenes@Positions)!=nbrows){
                msg <- c(msg, paste0("EmigrationGenes(): Positions must have ", nbrows ," entries with the current settings!"))
            }

            # NbOfPositions
            if(!is.null(object@gene@Traits@EmigrationGenes@NbOfPositions) && length(object@gene@Traits@EmigrationGenes@NbOfPositions)!=nbrows){
                msg <- c(msg, paste0("EmigrationGenes(): NbOfPositions must have ", nbrows ," entries with the current settings!"))
            }

            # ExpressionType
            if(length(object@gene@Traits@EmigrationGenes@ExpressionType)!=nbrows){
                msg <- c(msg, paste0("EmigrationGenes(): ExpressionType must have ", nbrows ," entries with the current settings!"))
            }

            # InitialAlleleDistribution
            if(length(object@gene@Traits@EmigrationGenes@InitialAlleleDistribution)!=nbrows){
                msg <- c(msg, paste0("EmigrationGenes(): InitialAlleleDistribution must have ", nbrow ," entries with the current settings!"))
            }

            # InitialAlleleParameters
            if(nrow(object@gene@Traits@EmigrationGenes@InitialAlleleParameters)!=nbrows){
                msg <- c(msg, paste0("EmigrationGenes(): InitialAlleleParameters matrix must have ", nbrow ," rows with the current settings!"))
            }

            # IsInherited
            if(length(object@gene@Traits@EmigrationGenes@IsInherited)!=nbrows){
                msg <- c(msg, paste0("EmigrationGenes(): IsInherited must have ", nbrows ," entries with the current settings!"))
            }

            # MutationDistribution
            if(length(object@gene@Traits@EmigrationGenes@MutationDistribution)!=nbrows){
                msg <- c(msg, paste0("EmigrationGenes(): MutationDistribution must have ", nbrows ," entries with the current settings!"))
            }

            # MutationParameters
            if(nrow(object@gene@Traits@EmigrationGenes@MutationParameters)!=nbrows){
                msg <- c(msg, paste0("EmigrationGenes(): MutationParameters matrix must have ", nbrows ," rows with the current settings!"))
            }

            # MutationRate
            if(length(object@gene@Traits@EmigrationGenes@MutationRate)!=nbrows){
                msg <- c(msg, paste0("EmigrationGenes(): MutationRate must have ",nbrows ,"  entries with the current settings!"))
            }

            # OutputValues
            if(length(object@gene@Traits@EmigrationGenes@OutputValues)!=nbrows){
                msg <- c(msg, paste0("EmigrationGenes(): OutputValues must have ", nbrows ," entries with the current settings!"))
            }

        }
    }
    ## Transfer: if IndVar is set, check if corresponding genetics module (CRW, SMS, Kernel) is set correctly
    if (object@dispersal@Transfer@IndVar) {
        # check transfer mode
        if (class(object@dispersal@Transfer)[1] == "CorrRW") {
            if (class(object@gene@Traits@CorrRWGenes)[1]=="logical") {
                if (!object@gene@Traits@CorrRWGenes) {
                    msg <- c(msg, 'Traits() and CorrRWGenes(): IndVar is set for CorrRW, but CorrRWGenes() module is not set!')
                } else {
                    msg <- c(msg, "CorrRWGenes must be an object of class \"CorrRWTraitsParams\" !")
                }
            } else if (class(object@gene@Traits@CorrRWGenes)[1]=="CorrRWTraitsParams"){
                # Determine matrix layout for all parameters according to sexdep and densdep
                nbrows <- 2

                # Positions
                if(length(object@gene@Traits@CorrRWGenes@Positions)!=nbrows){
                    msg <- c(msg, paste0("CorrRWGenes(): Positions must have ", nbrows ," entries!"))
                }

                # NbOfPositions
                if(!is.null(object@gene@Traits@CorrRWGenes@NbOfPositions) && length(object@gene@Traits@CorrRWGenes@NbOfPositions)!=nbrows){
                    msg <- c(msg, paste0("CorrRWGenes(): NbOfPositions must have ", nbrows ," entries!"))
                }

                # ExpressionType
                if(length(object@gene@Traits@CorrRWGenes@ExpressionType)!=nbrows){
                    msg <- c(msg, paste0("CorrRWGenes(): ExpressionType must have ", nbrows ," entries!"))
                }

                # InitialAlleleDistribution
                if(length(object@gene@Traits@CorrRWGenes@InitialAlleleDistribution)!=nbrows){
                    msg <- c(msg, paste0("CorrRWGenes(): InitialAlleleDistribution must have ", nbrow ," entries!"))
                }

                # InitialAlleleParameters
                if(nrow(object@gene@Traits@CorrRWGenes@InitialAlleleParameters)!=nbrows){
                    msg <- c(msg, paste0("CorrRWGenes(): InitialAlleleParameters matrix must have ", nbrow ," rows!"))
                }

                # IsInherited
                if(length(object@gene@Traits@CorrRWGenes@IsInherited)!=nbrows){
                    msg <- c(msg, paste0("CorrRWGenes(): IsInherited must have ", nbrows ," entries!"))
                }

                # MutationDistribution
                if(length(object@gene@Traits@CorrRWGenes@MutationDistribution)!=nbrows){
                    msg <- c(msg, paste0("CorrRWGenes(): MutationDistribution must have ", nbrows ," entries!"))
                }

                # MutationParameters
                if(nrow(object@gene@Traits@CorrRWGenes@MutationParameters)!=nbrows){
                    msg <- c(msg, paste0("CorrRWGenes(): MutationParameters matrix must have ", nbrows ," rows!"))
                }

                # MutationRate
                if(length(object@gene@Traits@CorrRWGenes@MutationRate)!=nbrows){
                    msg <- c(msg, paste0("CorrRWGenes(): MutationRate must have ",nbrows ,"  entries!"))
                }

                # OutputValues
                if(length(object@gene@Traits@CorrRWGenes@OutputValues)!=nbrows){
                    msg <- c(msg, paste0("CorrRWGenes(): OutputValues must have ", nbrows ," entries!"))
                }

            }
        }
        if (class(object@dispersal@Transfer)[1] == "StochMove") {
            if (class(object@gene@Traits@SMSGenes)[1]=="logical") {
                if (!object@gene@Traits@SMSGenes) {
                    msg <- c(msg, 'Traits() and SMSGenes(): IndVar is set for Transfer, but SMSGenes() module is not set!')
                } else {
                    msg <- c(msg, "SMSGenes must be an object of class \"SMSTraitsParams\" !")
                }
            } else if (class(object@gene@Traits@SMSGenes)[1]=="SMSTraitsParams") {
                # DP or (if GoalBias =T) DP + goalBias + alphaDB + betaDB
                if (object@dispersal@Transfer@GoalType == 2){
                    nbrows <- 4
                } else {
                    nbrows <- 1
                }

                # Positions
                if(length(object@gene@Traits@SMSGenes@Positions)!=nbrows){
                    msg <- c(msg, paste0("SMSGenes(): Positions must have ", nbrows ," entries with the current settings!"))
                }

                # NbOfPositions
                if(!is.null(object@gene@Traits@SMSGenes@NbOfPositions) && length(object@gene@Traits@SMSGenes@NbOfPositions)!=nbrows){
                    msg <- c(msg, paste0("SMSGenes(): NbOfPositions must have ", nbrows ," entries with the current settings!"))
                }

                # ExpressionType
                if(length(object@gene@Traits@SMSGenes@ExpressionType)!=nbrows){
                    msg <- c(msg, paste0("SMSGenes(): ExpressionType must have ", nbrows ," entries with the current settings!"))
                }

                # InitialAlleleDistribution
                if(length(object@gene@Traits@SMSGenes@InitialAlleleDistribution)!=nbrows){
                    msg <- c(msg, paste0("SMSGenes(): InitialAlleleDistribution must have ", nbrow ," entries with the current settings!"))
                }

                # InitialAlleleParameters
                if(nrow(object@gene@Traits@SMSGenes@InitialAlleleParameters)!=nbrows){
                    msg <- c(msg, paste0("SMSGenes(): InitialAlleleParameters matrix must have ", nbrow ," rows with the current settings!"))
                }

                # IsInherited
                if(length(object@gene@Traits@SMSGenes@IsInherited)!=nbrows){
                    msg <- c(msg, paste0("SMSGenes(): IsInherited must have ", nbrows ," entries with the current settings!"))
                }

                # MutationDistribution
                if(length(object@gene@Traits@SMSGenes@MutationDistribution)!=nbrows){
                    msg <- c(msg, paste0("SMSGenes(): MutationDistribution must have ", nbrows ," entries with the current settings!"))
                }

                # MutationParameters
                if(nrow(object@gene@Traits@SMSGenes@MutationParameters)!=nbrows){
                    msg <- c(msg, paste0("SMSGenes(): MutationParameters matrix must have ", nbrows ," rows with the current settings!"))
                }

                # MutationRate
                if(length(object@gene@Traits@SMSGenes@MutationRate)!=nbrows){
                    msg <- c(msg, paste0("SMSGenes(): MutationRate must have ",nbrows ,"  entries with the current settings!"))
                }

                # OutputValues
                if(length(object@gene@Traits@SMSGenes@OutputValues)!=nbrows){
                    msg <- c(msg, paste0("SMSGenes(): OutputValues must have ", nbrows ," entries with the current settings!"))
                }

            }
        }

        if (class(object@dispersal@Transfer)[1] == "DispersalKernel") {
            if (class(object@gene@Traits@KernelGenes)[1]=="logical") {
                if (!object@gene@Traits@KernelGenes) {
                    msg <- c(msg, 'Traits() and KernelGenes(): IndVar is set for Transfer, but KernelGenes() module is not set!')
                } else {
                    msg <- c(msg, "KernelGenes must be an object of class \"KernelTraitsParams\" !")
                }
            } else if (class(object@gene@Traits@SMSGenes)[1]=="KernelTraitsParams") {
                # DoubleKernel: Kernel1 Kernel2 Kernel_probability
                if (object@dispersal@Transfer@DoubleKernel == TRUE){
                    nbrows <- 3
                } else {
                    nbrows <- 1
                }
                if (object@dispersal@Transfer@SexDep) {
                    nbrows = nbrows * 2 # it should be two rows
                } else {
                    nbrows = nbrows * 1
                }

                # Positions
                if(length(object@gene@Traits@KernelGenes@Positions)!=nbrows){
                    msg <- c(msg, paste0("KernelGenes(): Positions must have ", nbrows ," entries with the current settings!"))
                }

                # NbOfPositions
                if(!is.null(object@gene@Traits@KernelGenes@NbOfPositions) && length(object@gene@Traits@KernelGenes@NbOfPositions)!=nbrows){
                    msg <- c(msg, paste0("KernelGenes(): NbOfPositions must have ", nbrows ," entries with the current settings!"))
                }

                # ExpressionType
                if(length(object@gene@Traits@KernelGenes@ExpressionType)!=nbrows){
                    msg <- c(msg, paste0("KernelGenes(): ExpressionType must have ", nbrows ," entries with the current settings!"))
                }

                # InitialAlleleDistribution
                if(length(object@gene@Traits@KernelGenes@InitialAlleleDistribution)!=nbrows){
                    msg <- c(msg, paste0("KernelGenes(): InitialAlleleDistribution must have ", nbrow ," entries with the current settings!"))
                }

                # InitialAlleleParameters
                if(nrow(object@gene@Traits@KernelGenes@InitialAlleleParameters)!=nbrows){
                    msg <- c(msg, paste0("KernelGenes(): InitialAlleleParameters matrix must have ", nbrow ," rows with the current settings!"))
                }

                # IsInherited
                if(length(object@gene@Traits@KernelGenes@IsInherited)!=nbrows){
                    msg <- c(msg, paste0("KernelGenes(): IsInherited must have ", nbrows ," entries with the current settings!"))
                }

                # MutationDistribution
                if(length(object@gene@Traits@KernelGenes@MutationDistribution)!=nbrows){
                    msg <- c(msg, paste0("KernelGenes(): MutationDistribution must have ", nbrows ," entries with the current settings!"))
                }

                # MutationParameters
                if(nrow(object@gene@Traits@KernelGenes@MutationParameters)!=nbrows){
                    msg <- c(msg, paste0("KernelGenes(): MutationParameters matrix must have ", nbrows ," rows with the current settings!"))
                }

                # MutationRate
                if(length(object@gene@Traits@KernelGenes@MutationRate)!=nbrows){
                    msg <- c(msg, paste0("KernelGenes(): MutationRate must have ",nbrows ,"  entries with the current settings!"))
                }

                # OutputValues
                if(length(object@gene@Traits@KernelGenes@OutputValues)!=nbrows){
                    msg <- c(msg, paste0("KernelGenes(): OutputValues must have ", nbrows ," entries with the current settings!"))
                }


            }
        }


    }
    ## Settlement: if IndVar is set, check if corresponding genetics module is set correctly
    if (object@dispersal@Settlement@IndVar) {
        if (class(object@gene@Traits@SettlementGenes)[1]=="logical") {
            if (!object@gene@Traits@SettlementGenes) {
                msg <- c(msg, 'Traits() and SettlementGenes(): IndVar is set for Settlement, but SettlementGenes() module is not set!')
            } else {
                msg <- c(msg, "SettlementGenes must be an object of class \"SettlementTraitsParams\" !")
            }
        } else if (class(object@gene@Traits@SettlementGenes)[1]=="SettlementTraitsParams"){
            # Determine matrix layout for all parameters according to sexdep and densdep
            nbrows <- 3
            if (object@dispersal@Settlement@SexDep) {
                nbrows = nbrows * 2 # it should be two rows
            }

            # Positions
            if(length(object@gene@Traits@SettlementGenes@Positions)!=nbrows){
                msg <- c(msg, paste0("SettlementGenes(): Positions must have ", nbrows ," entries with the current settings!"))
            }

            # NbOfPositions
            if(!is.null(object@gene@Traits@SettlementGenes@NbOfPositions) && length(object@gene@Traits@SettlementGenes@NbOfPositions)!=nbrows){
                msg <- c(msg, paste0("SettlementGenes(): NbOfPositions must have ", nbrows ," entries with the current settings!"))
            }

            # ExpressionType
            if(length(object@gene@Traits@SettlementGenes@ExpressionType)!=nbrows){
                msg <- c(msg, paste0("SettlementGenes(): ExpressionType must have ", nbrows ," entries with the current settings!"))
            }

            # InitialAlleleDistribution
            if(length(object@gene@Traits@SettlementGenes@InitialAlleleDistribution)!=nbrows){
                msg <- c(msg, paste0("SettlementGenes(): InitialAlleleDistribution must have ", nbrow ," entries with the current settings!"))
            }

            # InitialAlleleParameters
            if(nrow(object@gene@Traits@SettlementGenes@InitialAlleleParameters)!=nbrows){
                msg <- c(msg, paste0("SettlementGenes(): InitialAlleleParameters matrix must have ", nbrow ," rows with the current settings!"))
            }

            # IsInherited
            if(length(object@gene@Traits@SettlementGenes@IsInherited)!=nbrows){
                msg <- c(msg, paste0("SettlementGenes(): IsInherited must have ", nbrows ," entries with the current settings!"))
            }

            # MutationDistribution
            if(length(object@gene@Traits@SettlementGenes@MutationDistribution)!=nbrows){
                msg <- c(msg, paste0("SettlementGenes(): MutationDistribution must have ", nbrows ," entries with the current settings!"))
            }

            # MutationParameters
            if(nrow(object@gene@Traits@SettlementGenes@MutationParameters)!=nbrows){
                msg <- c(msg, paste0("SettlementGenes(): MutationParameters matrix must have ", nbrows ," rows with the current settings!"))
            }

            # MutationRate
            if(length(object@gene@Traits@SettlementGenes@MutationRate)!=nbrows){
                msg <- c(msg, paste0("SettlementGenes(): MutationRate must have ",nbrows ,"  entries with the current settings!"))
            }

            # OutputValues
            if(length(object@gene@Traits@SettlementGenes@OutputValues)!=nbrows){
                msg <- c(msg, paste0("SettlementGenes(): OutputValues must have ", nbrows ," entries with the current settings!"))
            }

        }
    }
    # if( ...(object@gene) & !anyIndVar) # TODO: check if genetics module is set but no variable traits -> give warning in this case

    #INITIALISATION
    validObject(object@init)
    if (object@control@landtype == 9) { # artificial land
        if (object@init@InitType) {
            msg <- c(msg, 'Initialise(): InitType must be set to 0 (Free initialisation) for an artificial landscape!')
        }
        else {
            if (object@init@minX > object@land@dimX) {
                msg <- c(msg, 'Initialise(): minX exceeds the landscape dimensions!')
            }
            else {
                if (object@init@maxX > object@land@dimX) {
                    msg <- c(msg, 'Initialise(): maxX exceeds the landscape dimensions!')
                }
            }
            if (object@init@minY > object@land@dimY) {
                msg <- c(msg, 'Initialise(): minY exceeds the landscape dimensions!')
            }
            else {
                if (object@init@maxY > object@land@dimY) {
                    msg <- c(msg, 'Initialise(): maxY exceeds the landscape dimensions!')
                }
            }
        }
    }
    else {  # imported land
        if (object@init@InitType == 1 && !object@control@speciesdist) {
            msg <- c(msg, 'Initialise(): A species distribution map has to be loaded via the \'land\' module if InitType = 1 (initialisation from loaded species distribution map) !')
        }
        if (object@init@InitType == 2 && is.null(object@init@InitIndsFile)) { # from initial individuals list from list of data.frames in 'InitIndsList'; NOTE:was != "NULL" in public repo
            if(length(object@init@InitIndsList)!=object@simul@Replicates) {
                msg <- c(msg, 'Initialise(): Number of elements in InitIndsList must equal the number of Replicates!')
            }
        }
    }
    if (object@control@stagestruct) {
        if (anyNA(object@init@InitAge) || length(object@init@InitAge) == 0){
            msg <- c(msg, 'Initialise(): InitAge must be set!')
        }
        else {
            if (!object@init@InitAge %in% c(0,1,2) && object@init@InitType != 2){
                msg <- c(msg, 'Initialise(): InitAge must be 0, 1 or 2!')
            }
        }
        if (object@init@InitType != 2) {
            if ( anyNA(object@init@PropStages) || length(object@init@PropStages) == 0 ){
                msg <- c(msg, 'Initialise(): PropStages must be set!')
            }
            else {
                if(length(object@init@PropStages) != object@control@stages) {
                    msg <- c(msg, 'Initialise(): PropStages must have a length equal to number of stages!')
                }
                else{
                    if(any(object@init@PropStages < 0.0) | any(object@init@PropStages > 1.0)) {
                        msg <- c(msg, 'Initialise(): All elements of PropStages must be in the closed interval [0,1]!')
                    }
                    else{
                        if (object@init@PropStages[1] != 0.0) {
                            msg <- c(msg, 'Initialise(): Initial proportion of the juvenile stage (PropStages[1]) must be 0.0!')
                        }
                        else{
                            if (length(object@init@PropStages)>1 && sum(object@init@PropStages) != 1.0) {
                                msg <- c(msg, 'Initialise(): The elements of PropStages must sum to 1!')
                            }
                        }
                    }
                }
            }
        }
    }
    else{
        if (length(object@init@PropStages)>1 || !(object@init@PropStages[1] %in% c(0,-9))) {
            msg <- c(msg, 'PropStages is not used for a population without stage structure.')
        }
    }
    ## ReturnStages: FALSE, or one entry per stage (the first entry being stage 0 = juveniles)
    if (!(length(object@simul@ReturnStages) == 1 && !object@simul@ReturnStages[1])) {
        if (!is(object@demog@StageStruct, "StagesParams")) {
            msg <- c(msg, 'Simulation(): ReturnStages must be FALSE in a model without stage structure.')
        }
        else if (length(object@simul@ReturnStages) != object@demog@StageStruct@Stages) {
            msg <- c(msg, paste0('Simulation(): ReturnStages must be FALSE or have exactly one entry per stage (',
                                 object@demog@StageStruct@Stages, ' entries, the first entry being stage 0 = juveniles).'))
        }
    }
    ## Management
    validObject(object@management)
    if (is(object@management@Translocation, "TranslocationParams")) {
        msg <- c(msg, .checkManagementYears(object@management@Translocation@years,
                                            object@management@Translocation@TransLocMat[, 1],
                                            object@simul@Years, "Translocation"))
    }
    if (is(object@management@Harvesting, "HarvestingParams")) {
        msg <- c(msg, .checkManagementYears(object@management@Harvesting@years,
                                            object@management@Harvesting@HarvestMat[, 1],
                                            object@simul@Years, "Harvesting"))
    }
    if (is.null(msg)) TRUE else msg}
)

# Management events can only take place in simulated years. Years are numbered from 0, the simulation
# runs the years 0 to Years - 1. RScore rejects other years only after the simulation has been started
# (error 600); checking them here reports the problem already when the RSsim object is created.
# 'years' = the years slot, 'matYears' = first column of the event matrix; -9 = no events.
.checkManagementYears <- function(years, matYears, nYears, what) {
    allYears <- unique(c(years, matYears))
    allYears <- allYears[!is.na(allYears) & allYears != -9]
    bad <- sort(allYears[allYears < 0 | allYears >= nYears | allYears %% 1 != 0])
    if (length(bad) > 0) {
        return(paste0(what, "(): years must be whole numbers from 0 to Years - 1 (= ", nYears - 1,
                      "), because the simulation runs the years 0 to ", nYears - 1,
                      " (the first simulated year is year 0). Invalid year(s): ", paste(bad, collapse = ", "), "."))
    }
    NULL
}
setMethod("show", "RSparams", function(object){
    print(object@control)
    cat("\n")
    print(object@simul)
    cat("\n")
    print(object@land)
    cat("\n")
    print(object@demog)
    cat("\n")
    print(object@dispersal)
    cat("\n")
    hasGenetics <- any(object@control@neutralgenetics, object@control@geneticload, object@dispersal@Emigration@IndVar, object@dispersal@Transfer@IndVar, object@dispersal@Settlement@IndVar)
    if(hasGenetics){
        print(object@gene)
        cat("\n")
    }
    print(object@management)
    cat("\n")
    print(object@init)}
)
