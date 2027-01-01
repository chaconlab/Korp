/************************************************************************
*                           KORP                                        *
 *************************************************************************
 * This Knowledge & Orientation-based Residue-level Potential (KORP)     *
 * was developed in Pablo Chacon's lab (http://chaconlab.org) by:        *
 * (c) Jose Ramon Lopez-Blanco and Pablo Chacon.                         *
 * IQFR-CSIC's Structural Bioinformatics Group (2011-2017).              *
 *************************************************************************
*                                                                       *
*                                                                       *
*************************************************************************
* This program is free software; you can redistribute it and/or modify  *
* it under the terms of the GNU General Public License as published by  *
* the Free Software Foundation; either version 2 of the License, or     *
* (at your option) any later version.                                   *
************************************************************************/

/*######################################################################
# NOTES about "korp", the program to generate the maps (not provided). #
########################################################################

# Contacts library generation with KORP
---------------------------------------

cd /home/mon/korp/Pisces2Aid50NCAC/
time korp PISCES_id50_r2A.txt -c 16 --nocont --nosas --notest --disk -f 10 -o pisces2A50c16f10


# MAPs generation with KORP
---------------------------

cd /home/mon/korp/Pisces2Aid50NCAC/

# For protein modeling:
korp asdf -l Pisces2A50c16f10_cont.bin --disk -d 6 -c 16 --nr 10 -n 50 --nc 8 --bnb 4 --izero 1e-6 --bf 0.8 -o korp2A50c16f10_6Dr10n50c8b4yz6bf08

# For loops modeling:
korp asdf -l Pisces2A50c16f10_cont.bin --disk -d 6 -c 16 --nr 10 -n 50 --nc 8 --bnb 4 --izero 1e-6 --bf 0.8 --sss CTB -o korp2A50c16f10_6Dr10n50c8b4yz6ssCTBbf08


# To get the input text files for korpe
---------------------------------------
awk '{print $1}' casp12dcsel20_TMall.txt | sed s/.pdb/""/g > casp12dcsel20.txt


# Using our KORP program to generate statistics
-----------------------------------------------
time korp casp12dcsel20_TMall.txt --notest --nosas --idlen 7 --scrthr 0.5 --nthreads 1 --override_relaxed -m ../korp6Dv101prot.bin -o korp2A50c16f10_6Dr10n50c8b4yz6bf08
time korp casp12dcbest150_TMall.txt --notest --nosas --idlen 7 --scrthr 0.5 --nthreads 1 --override_relaxed -m ../korp6Dv101prot.bin -o korp2A50c16f10_6Dr10n50c8b4yz6bf08
time korp casp11dcsel20_TMall.txt --notest --nosas --idlen 7 --scrthr 0.5 --nthreads 1 --override_relaxed -m ../korp6Dv101prot.bin -o korp2A50c16f10_6Dr10n50c8b4yz6bf08
time korp casp11dcbest150_TMall.txt --notest --nosas --idlen 7 --scrthr 0.5 --nthreads 1 --override_relaxed -m ../korp6Dv101prot.bin -o korp2A50c16f10_6Dr10n50c8b4yz6bf08
time korp casp10dcsel20_TMall.txt --notest --nosas --idlen 7 --scrthr 0.5 --nthreads 1 --override_relaxed -m ../korp6Dv101prot.bin -o korp2A50c16f10_6Dr10n50c8b4yz6bf08
time korp casp10dcbest150_TMall.txt --notest --nosas --idlen 7 --scrthr 0.5 --nthreads 1 --override_relaxed -m ../korp6Dv101prot.bin -o korp2A50c16f10_6Dr10n50c8b4yz6bf08
time korp rosetta41_TMall.txt --notest --nosas --idlen 4 --scrthr 0.5 --nthreads 1 --override_relaxed -m ../korp6Dv101prot.bin -o korp2A50c16f10_6Dr10n50c8b4yz6bf08
time korp rosetta3DR41_TMall.txt --notest --nosas --idlen 4 --scrthr 0.5 --nthreads 1 --override_relaxed -m ../korp6Dv101prot.bin -o korp2A50c16f10_6Dr10n50c8b4yz6bf08
time korp itasser56_TMall.txt --notest --nosas --idlen 4 --scrthr 0.5 --nthreads 1 --override_relaxed -m ../korp6Dv101prot.bin -o korp2A50c16f10_6Dr10n50c8b4yz6bf08
time korp itasser3DR56_TMall.txt --notest --nosas --idlen 4 --scrthr 0.5 --nthreads 1 --override_relaxed -m ../korp6Dv101prot.bin -o korp2A50c16f10_6Dr10n50c8b4yz6bf08
time korp 3DR200_TMall.txt --notest --nosas --idlen 5 --scrthr 0.5 --nthreads 1 --override_relaxed -m ../korp6Dv101prot.bin -o korp2A50c16f10_6Dr10n50c8b4yz6bf08

*The KORP-6D potential map for loop modeling is "korp6Dv101loop.bin" (v1.01) and corresponds to the korp2A50c16f10_6Dr10n50c8b4yz6ssCTBbf08_map.bin file.
 The KORP-6D potential map for protein modeling is "korp6Dv101prot.bin" (v1.01) and corresponds to the korp2A50c16f10_6Dr10n50c8b4yz6bf08_map.bin file.
*/

#include <iostream>
#include <armadillo> // Armadillo linear algebra library (for GMM) http://arma.sourceforge.net/docs.html (documentation)
using namespace arma; // Namespace for Armadillo linear algebra library
#include <omp.h> // OpenMP is required by Multi-threaded Armadillo

#include <stdio.h> // needed by some compilers
#include <math.h>
#include <cli/CmdLine.h>
#include "korp_fram.h"
#include "korp_io.h"
#include "korp_mem.h"
#include "korp_core.h"
#include "korp_gmm.h"
#include "quicksort.h"
#include "libpdb/include/pdbIter.h"
#include "rtime.h" // Real-timer (Santi's)
#include "libtools/include/Mersenne.h" // Mersenne Twister Random Number generator

// CHARs
char temp[FILENAME];
char temp2[FILENAME];
char pdb_file[FILENAME];
char out_file[FILENAME];
char lib_file[FILENAME];
char map_file[FILENAME];
char wmap_file[FILENAME];
char aux_suffix[50]; // Suffix for Secondary Structure (SS) and Solvent Accessible Surface (SAS) files
char selected_sss[50]="\0"; // Selected Secondary Structures for contacts library generation: H->Helix, E->Strand, C->Coil, T->Turn, B->Bridge, or G->310-helix
char scells[4*MAXSHELLS]; // Comma-separated Array with the number of cells (orientations) per shell
char sbounds[10*(MAXSHELLS+1)];
char frame_model = 1; // Set the interaction frame model (AA, AAP, etc...)
char wx = 'O'; // X aminoacid for weighting optimization
char wy = 'O'; // Y aminoacid for weighting optimization
char nft=1; // Number of frame types
char *aas; // Mapping identifiers to indices (WARNING, the sequential order must match "mapping" array)
char *fras; // Frame IDs (just to dump some info)
char **mapping; // Interaction frames mapping
char smapping[10] = {0,0,0,0,0,0,0,0,0,0}; // Sequential distance Mapping. It returns the "s" index for the corresponding Bonding (or Non-Bonding) interaction

// INTs
int model = 0; // CG-model
int verb = 0; // Verbose level
int nintres; // Number of interacting residues (to convert "aas" array into "iaa" array)
int nintfra; // Number of interacting frames (some residues would be mapped together)
size_t contblock = 10000; // Number of contacts that are re-allocated at a time.
int datablock = 10000; // Chunk of data for GMM memory reallocation (Warning: Do not reach 100000, otherwise it takes very much memory at start)
int nr = 11; // Number of radial bins
int idlen = 4; // PDB-ID name length convention... (4 in general, 5 for 3DR bench, or 7 for CASPs)
int scrcol = 7; // PDB score column in input file (eg. 7 is GDT-TS score)
int ncells[MAXSHELLS]; // Array with the number of cells per shell
int mynorm = 5; // Map normalization mode
int colbypass = 0; // If not 0, use the "colbypass" column as energy instead of KORP-energy to obtain statistics
int mesh_type; // Meshing type
int nchis = 1; // Number of bins in Chi dimension
int reftype = 1; // Reference state type (ORDER_AVE, KBP, DFIRE, etc...)
int dimensions = 3; // Number of dimensions considered in potential map (3= 3D, 6= 6D).
int nonbonding = 1; // Sequential separation between consecutive residues lower threshold (sij=|i-j|, where i,j are residue indices) to consider contacts as non-bonding (|i-j|>sij).
int nonbonding2 = 6; // Sequential separation between consecutive residues upper threshold (sij=|i-j|, where i,j are residue indices) to consider contacts as bonding (|i-j|<sij).
int pbar = 100000; // Number of points explored per progress-bar update (depends on method)
int pblen = 60; // Progress-bar length
int reference_stats = 0; // Values >0 output some statistics about reference maps (only during potential map generation stage)
int ngauss = 10; // Number of gaussians for GMM
int nthreads = 0; // Number of threads for GMM (=0 uses the maximum available)
int nkm = 10; // Number of K-Means steps
int nem = 5; // Number of Expectation Maximization steps (Maximum-Likelihood)
int dngauss = 1; // Number of gaussians increment (delta)
int nrepeats = 1; // Number of repeats
int nre = 0; // Number of resamples for GMM (0= disabled)
int bonding_thr = 9; // Number of residues limit to consider bonding interactions (greater values will be non-bonding)
int selected_sas = 0; // Minimal (+) or Maximal (-) Solvent Accessible Surface to consider contacts (=0 for all)
unsigned int seed; // random number generator seed

// FLOATs
float scrthr = 0.8; // GDT-TS score cutoff for statistics computation
float cutoff = 12.0; // Contact distance threshold
float br[MAXSHELLS+1]; // Radial shells boundaries
float minr = 3.0; // Minimum radial distance
float bonding_factor = 0.3; // Bonding energy factor (typically 0.3)
float sippl_sigma = 0.0; // Sippl's sigma (see Robertson and Varani 2007) (=0 disabled, =50 a good value)
float adc_cutoff = 5.0; // ADC's inter-atomic distance cutoff to consider contact between residues i and j [Angstroms, A].
float wxy = 1.0; // Weight factor for xy interaction
float better_targets = 0.0; // Threshold to show target ids with better score than such value
float resigma = 0.2; // Re-sampling sigma for GMM (normal distribution)
float izero = 0.0; // interaction specific zero ("xy")
float tzero = 0.0; // not-specific zero ("all")
float dist2small = 0.5; // Too-small inter-CA distance
float fmapping[10] = {1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0}; // Sequential distance Mapping. It returns the "s" index for the corresponding Bonding (or Non-Bonding) interaction
float keep_contacts = 1.0; // Contacts ratio to be considered (set <1.0 to enabled)

// BOOLs
bool debug = false;
bool nosas_switch = false; // Set True to disable SAS calculations (much faster!)
bool noang_switch = false; // Set True to disable all Spherical coordinates calculations (faster!)
bool notest_switch = false; // Set True to disable initial testing on input PDBs.
bool override = false; // If true, it does not stop for minor errors and/or warnings...
bool nocont_switch = false; // Set True to disable Raw contacts output
bool makelib_switch = false; // Set True to enable contacts library creation
bool map_switch = false; // If True, then all previous stages to Map creation are automatically disabled
bool override_relaxed = false; // Set True to use Native energy instead of the average energy of the relaxed (near-native) structures.
bool tau_switch = false; // Set True to compute and write the contacts distribution for a given map. (Equation 12 in ICOSA paper)
bool gplot_switch = false; // Set True to enable GNUplot output (output *.gp files)
bool use_bonding = false; // =true to use bonding energy map as well
bool each_bonding = false; // =true to consider each i+nb, i+nb+1, ..., i+nb+bnb, bonding interaction individually.
bool symNB = false; // =true to enable symmetry in Non-Bonding interactions (ij == ji)
bool use_ji = false; // =true to use j-i specific maps (in addition to i-j) when (ij != ji)
bool include_native = false; // Set true to consider native structure as decoy for near-native (>scrthr) detection
bool disk_switch = false; // Set true to enable direct dump to disk for contacts binary file
bool cutoff_specified; // true if some cutoff was specified by parser
bool bf_specified; // true if bounding factor specified by parser
bool noenergy_switch = false; // Set True to disable energy-file (_korp.txt or _bypass.txt) output
bool disable_byAA = true; // Set False to enable the "byAA" 3D potential maps output (a plain text file 3 times bigger than the binary map)
bool use_intra = true; // Uses (true) or not uses (false) Intra-chain contacts
bool use_inter = true; // Uses (true) or not uses (false) Inter-chain contacts
bool constant_sigma = true; // true= Constant Sippl's sigma, false= i-j-pair-number-of-contacts dependent
bool compute_stats = false; // true= Compute several statistics (i-j-r number of contacts)
bool adc_switch = false; // Set "true" to check interactions using ADC (Atom Distance Criteria). See: Sun and He, PlosONE (2011).
bool other_reference = false; // Other Reference philosophy (20 different references model)
bool wxy_switch = false; // Set true to enable XY interaction optimization
bool wmap_switch = false; // It is true if a Weights Map is input
bool fullgauss = false; // Set either true or false for using Full (asymmetric) or Diagonal (spherical) Gaussian functions in the GMM
bool gmm_switch = false; // Set true to enable the GMM Fest...
bool gmm_resample = false; // Set true to enable the GMM resampling stuff (either observables or logp)
bool gmm_obs = false; // Set true to enable "observables" map, otherwise "logp" maps.
bool gmm_logp = false; // Set true to enable direct logp goodness-of-fit evaluation.
bool gmm_tryall = false; // Set true to force reaching --ngauss during determination of the best number of gaussians. (Default=disabled)", false);
bool normbydist = true; // Normalize energies by distance shell if true (OrderAVE's "hidden" normalization)
bool normref = true; // Reference state normalization switch, i.e. considering p_ref=1 in Ln(p_obs/p_ref)

bool stride_switch = false; // STRIDE input files will provide Secondary Structure (SS) and Solvent Accessible Surface (SAS) data
bool sas_and = false; // Set true to enable AND logic for SAS, otherwise OR logic

// Initializing frames mapping
void initFrames(char frame_model, char ***p_mapping);

// Input parser
using namespace TCLAP;
void parseOptions(int argc, char** argv)
{
    std::string temp;
    chacon::CmdLine cmd(prog,"Knowledge & Orientation-based Residue-level Potential tool", VERSION );

    try
    {
    	//
    	// Define REQUIRED arguments (no labeled)
    	//
    	UnlabeledValueArg<std::string> Pdb("pdb/txt","Single PDB input file or plain-text list with PDB filenames (one per line)", true, "default","pdb/txt");
    	cmd.add( Pdb );


    	//
    	// Define OPTIONAL arguments (labeled)
    	//
    	ValueArg<std::string> OutName("o","name", "Output filename (default=korp).",false,"korp","string");
        cmd.add( OutName );

        ValueArg<unsigned int> Seed("","seed", "Pre-define the random number generator SEED (Mersenne Twister) (default=random-seed from /dev/urandom)",false,386,"unsigned int");
		cmd.add( Seed );

        ValueArg<int> Verb("","verb", "Verbose level (0, 1, 2, ...) (Default=0)",false,0,"int");
        cmd.add( Verb );

        SwitchArg SasAnd("","sas_and", "Enable AND logic for SAS, otherwise OR logic.", false);
		cmd.add( SasAnd );

        ValueArg<int> Sas("","sas", "Minimal (+) or Maximal (-) Solvent Accessible Surface to consider contacts during library generation (=0 for all). (Default=0)",false,0,"int");
        cmd.add( Sas );

    	ValueArg<std::string> SSs("","sss", "Select these Secondary Structures for contacts library generation: H->Helix, E->Strand, C->Coil, T->Turn, B->Bridge, or G->310-helix.\n"
    			"E.g. CT will only select contacts involving any residue in Coils or Turns (default=all).",false,"\0","string");
        cmd.add( SSs );

        ValueArg<std::string> Stride("","stride", "STRIDE files suffix for Secondary Structure (SS) and Solvent Accessible Surface (SAS).",false,"sas","string");
        cmd.add( Stride );
        ValueArg<float> BetterTargets("","better_targets", "Show target ids with better score than this value (Default=disabled)",false,0.5,"float");
        cmd.add( BetterTargets );
        ValueArg<float> ReSigma("","resigma", "Re-sampling sigma for GMM (normal distribution) (Default=0.2)",false,0.2,"float");
        cmd.add( ReSigma );
        ValueArg<int> Nres("","nres", "Number of random re-samples for GMM. See --resigma option to define the sigma of the normal distribution. (Default=disabled).",false,0,"int");
        cmd.add( Nres );
        ValueArg<int> Nrep("","nrep", "Number of repeats to determine the best number of gaussians in GMM screening (Default=1).",false,1,"int");
        cmd.add( Nrep );
        ValueArg<int> Dngauss("","dng", "Delta (increment) of the Number of gaussians. Set >0 to enable GMM screening to determine the best number of gaussians. (Default=disabled).",false,0,"int");
        cmd.add( Dngauss );
        ValueArg<int> Nem("","nem", "Number of Expectation Maximization steps in GMM (Default=5).",false,5,"int");
        cmd.add( Nem );
        ValueArg<int> Nkm("","nkm", "Number of K-Means steps in GMM (Default=10).",false,10,"int");
        cmd.add( Nkm );
        SwitchArg FullGauss("","fullgauss", "Use Full (asymmetric, slower but more accurate) Gaussians in the GMM. By default, Diagonal (spherical) ones will be used.", false);
		cmd.add( FullGauss );
        ValueArg<int> NThreads("","nthreads", "Number of threads used (for GMM), all available (set using: export OMP_NUM_THREADS=N) by default.",false,0,"int");
        cmd.add( NThreads );
        ValueArg<int> NGauss("","ngauss", "Number of gaussians for GMM. Set >0 to enable GMMs stuff. (Default=disabled)",false,0,"int");
        cmd.add( NGauss );
        SwitchArg TryAll("","gmm_tryall", "Enable to force reaching --ngauss during determination of the best number of gaussians. (Default=disabled)", false);
		cmd.add( TryAll );
        SwitchArg GMMresample("","gmm_resample", "Enable GMM resampling into classic binned maps.", false);
		cmd.add( GMMresample );
        SwitchArg LogP("","gmm_logp", "Enable average Log(P) as goodness-of-fit to get the best GMM among repetitions. It's grid independent and it overrides --gmm_obs and defaults. (Default=disabled)", false);
		cmd.add( LogP );
        SwitchArg GMMobs("","gmm_obs", "Enable GMM resampling into observables, otherwise log(p) maps will be used instead.", false);
		cmd.add( GMMobs );

        ValueArg<std::string> WMap("w","wmap", "Weight factors for potential map.",false,"map","string");
        cmd.add( WMap );
        ValueArg<float> WeightXY("","wxy", "Weight factor for selected XY interaction (Default=1.0)",false,1.0,"float");
        cmd.add( WeightXY );
        ValueArg<char> WeightX("","wx", "X aminoacid for naive XY weight optimization (Default=disabled)",false,'O',"int");
        cmd.add( WeightX );
        ValueArg<char> WeightY("","wy", "Y aminoacid for naive XY weight optimization (Default=disabled)",false,'O',"int");
        cmd.add( WeightY );

        ValueArg<int> RefStats("","refstats", "Values >0 output some statistics about reference maps during potential map generation stage. (Default=0)",false,0,"int");
        cmd.add( RefStats );


        ValueArg<float> Sigma("s","sippl_sigma", "Sippl's sigma. See: Robertson and Varani 2007. If >0 constant value, <0 i-j dependent, =0 disabled (by default).",false,0.0,"int");
        cmd.add( Sigma );

        ValueArg<float> KeepContacts("","keep_contacts", "Percentage of contacts to be considered (randomly) in potential map generation stage, from 0 to 100%. (default=100)",false,100,"int");
        cmd.add( KeepContacts );

        SwitchArg NoIntra("","nointra", "Disable Intra-chain contacts (default=disabled).", false);
		cmd.add( NoIntra );

        SwitchArg NoInter("","nointer", "Disable Inter-chain contacts (default=disabled).", false);
		cmd.add( NoInter );

		SwitchArg NoEnergy("","noenergy", "Set True to disable energy-file, _korp.txt or _bypass.txt, output. (default=disabled)", false);
		cmd.add( NoEnergy );

		SwitchArg ByAA("","byaa", "Enable to output the 3D potential maps in plain text format (\"byAA\" file). Warning, such file is 3 times bigger than the binary map. (default=disabled)", false);
		cmd.add( ByAA );

		SwitchArg NoNormByDist("","nonormbydist", "Disable OrderAVE's energy normalization by distance shell. (default=disabled)", false);
		cmd.add( NoNormByDist );

		SwitchArg NoNormRef("","nonormref", "Disable reference state normalization, i.e. considering p_ref=1 in Ln(p_obs/p_ref). ONLY AVAILABLE FOR 6D, otherwise ignored (default=disabled)", false);
		cmd.add( NoNormRef );

		// MON: "tzero" seems not used, consider removal...
        ValueArg<float> TZero("","tzero", "not-specific zero (all) (Default=0.0)",false,0.0,"float");
        cmd.add( TZero );

        ValueArg<float> IZero("","izero", "Additive constant (k) for Pobs and Pref that prevents extreme values in energies: E=-Ln[(Pobs+k)/(Pref+k)] (Default=1e-8)",false,1e-8,"float");
        cmd.add( IZero );

		SwitchArg GPlot("","gplot", "Enable GNUplot output (output *.gp files). (default=disabled)", false);
		cmd.add( GPlot );

		SwitchArg Tau("","tau", "Enable to compute and write the contacts distribution for a given map (eq. 12 in ICOSA paper). (default=disabled)", false);
		cmd.add( Tau );

		SwitchArg OverRideRelaxed("","override_relaxed", "Enable to use Native energy instead of the average energy of the relaxed (near-native) structures.. (default=disabled)", false);
        cmd.add( OverRideRelaxed );

        ValueArg<int> IdLen("","idlen", "PDB-ID name length convention... 4 for Rosetta/iTasser, 5 for 3DRobot, 7 for CASPs, etc. (Default=4)",false,4,"int");
        cmd.add( IdLen );

		SwitchArg EachBonding("","each_bonding", "Consider each i+nb, i+nb+1, ..., i+nb+bnb, bonding interaction individually. (default=disabled)", false);
		cmd.add( EachBonding );

		SwitchArg SymmetryNB("","symNB", "Enable symmetry in Non-Bonding interactions in 3D (ij=ji). (default=disabled)", false);
		cmd.add( SymmetryNB );

		SwitchArg UseJI("","useJI", "THIS OPTION IS ALWAYS BETTER!! Enable using j-i specific maps in 3D (ij != ji). (default=disabled)", false);
		cmd.add( UseJI );

        ValueArg<float> BondingFactor("","bf", "Bonding energy factor, typically 0.3 goes fine. (Default=1.8)",false,1.8,"float");
        cmd.add( BondingFactor );

        ValueArg<int> NonBonding2("","bnb", "Bonding/Non-Bonding sequential threshold to consider contacts as bonding (|i-j| <= bnb) or non-bonding (|i-j| > bnb), where i,j are residue indices. Use -1 to disable bonding interactions, i.e. all will be considered non-bonding (Default=4)",false,4,"int");
        cmd.add( NonBonding2 );

        ValueArg<int> NonBonding("","nb", "Lower sequential threshold to consider contacts (|i-j| > nb, where i,j are residue indices). (Default=1)",false,1,"int");
        cmd.add( NonBonding );

		SwitchArg IncNat("","include_native", "Enable to consider native structure as decoy for near-native (>scrthr) detection. (default=disabled)", false);
		cmd.add( IncNat );

        ValueArg<float> ScrThr("","scrthr", "GDT-TS score cutoff for statistics computation. (Default=0.9)",false,0.9,"float");
        cmd.add( ScrThr );

        ValueArg<int> ScrCol("","scrcol", "Score column in input file (eg. 7 is GDT-TS score) (Default=7)",false,7,"int");
        cmd.add( ScrCol );

        ValueArg<float> Dist2Small("","dist2small", "Too-small inter-CA distance to detect poor PDB structures. (Default=0.5)",false,0.5,"float");
        cmd.add( Dist2Small );
        ValueArg<int> NCbins("","nc", "Number of Chi bins (Default=8)",false,8,"int");
        cmd.add( NCbins );
        ValueArg<int> NRbins("","nr", "Number of Radial bins (Default=10)",false,10,"int");
        cmd.add( NRbins );

        ValueArg<std::string> Map("m","map", "Potential map in binary format. (DEVELOPER's).",false,"map","string");
        cmd.add( Map );
        ValueArg<std::string> Lib("l","lib", "Contacts library in binary format. (DEVELOPER's).",false,"lib","string");
        cmd.add( Lib );
        SwitchArg OverRide("","override", "Disable premature exit for minor errors and/or warnings. (default=disabled)", false);
        cmd.add( OverRide );
        SwitchArg NoTest("","notest", "Disable initial testing on input PDBs. (default=disabled)", false);
        cmd.add( NoTest );
        SwitchArg NoSAS("","nosas", "Disable Solvent Accessible Surface (SAS) calculations (much faster!). (default=disabled)", false);
        cmd.add( NoSAS );
        SwitchArg NoAng("","noang", "Disable spherical coordinates calculations (r, theta,phi), only Cartesian coordinates will be computed (faster!). (default=disabled)", false);
        cmd.add( NoAng );
        SwitchArg NoCont("","nocont", "Disable raw contacts outputs. (default=disabled)", false);
        cmd.add( NoCont );
        SwitchArg Disk("","disk", "NOW MANDATORY!!! Enable direct dump to disk for contacts binary file. Recommended option for large PDB data sets or low RAM computers. (default=disabled)", false);
        cmd.add( Disk );
        ValueArg<int> ColByPass("","colbypass", "Bypass the energy found in \"colbypass\" column as energy to obtain statistics. 19=ICOSA 22=RW 23=RW+ 26=GOAP 27=DFIRE 28=GOAP_AG (Default=0, use KORP)",false,0,"int");
        cmd.add( ColByPass );
        ValueArg<int> Norm("","norm", "Map normalization mode (0, 1, 2, ...), just for visualization purposes (Default=5)",false,5,"int");
        cmd.add( Norm );
        ValueArg<int> RefType("","reftype", "Reference state type (1=ORDER_AVE, 2=KBP, 3=DFIRE, ...) (Default=1)",false,1,"int");
        cmd.add( RefType );

        ValueArg<std::string> NBounds("b","boundaries", "Boundaries per radial bin. By default, nr equally spaced bins between minr and maxr. "
        		"A comma separated array is also valid, e.g. \"3.5,5.0,6.0,7.0,8.0,9.5,11.0\". "
        		"The number of fields must match the number of shells specified with -n option. "
        		"Warning, --nr, --minr, and --maxr options will be overridden.",false,"","string");
        cmd.add( NBounds );

        ValueArg<std::string> NCells("n","ncells", "Number of orientational cells per shell (Default=36). "
        		"A comma separated array is also valid, e.g. \"10,20,50,20,30\". "
        		"The number of fields must match the number of radial bins specified with -b option.",false,"36","string");
        cmd.add( NCells );

        ValueArg<int> MeshType("","mesh", "Meshing type (0=Constant ncells, 1=Uniform cubes, ...) (Default=0)",false,0,"int");
        cmd.add( MeshType );
        ValueArg<float> MinR("","minr", "Minimum radial distance. (Default=3.0)",false,3.0,"float");
        cmd.add( MinR );
        ValueArg<float> ADCcut("","acut", "ADC's inter-atomic distance cutoff to consider contact between residues i and j [Angstroms, A]. (Default=5)",false,5,"float");
        cmd.add( ADCcut );
        SwitchArg ADC("a","adc", "Enable interaction checking with ADC (Atom Distance Criteria) [Sun and He, PlosONE (2011)]. (default=disabled)", false);
        cmd.add( ADC );
        ValueArg<float> CutOff("c","maxr", "Distance cutoff (or threshold or maximum radial distance) to consider contacts [Angstroms, A]. If not specified, it will be taken from contacts file. (Default=16)",false,16,"float");
        cmd.add( CutOff );
        ValueArg<int> FrameModel("f","frame_model", "Interaction Frame model:\n"
        		"10 => 1-frame/aa (3/6D): CA for distances and N,C for frames (default)\n"
        		"11 => 1-frame/aa (3/6D): CB for distance and N,C for frames\n"
        		"12 => 1-frame/aa (3/6D): O for distances and N,C for frames\n"
        		"13 => 1-frame/aa (3/6D): C for distances and N,CA for frames\n"
        		"14 => 1-frame/aa (3/6D): N for distances and CA,C for frames\n"
        		"20 => 2-frames/aa (3/6D): Core (CA for distances and N,C for frames) and Peptide (C for dist. and CA,O for frames)\n"
        		"21 => 2-frames/aa (3/6D): Core (CB for distances and N,C for frames) and Peptide (O for dist. and CA,C for frames)\n"
        		"22 => 2-frames/aa (3/6D): Core (CA for distances and N,C for frames) and Peptide (O for dist. and CA,C for frames)\n"
        		"26 => 2-frames/aa (3/6D): O:CA/C (O for distances and CA,C for frames), N:CA/CB (N for dist. and CA,CB for fram.)\n"
        		"36 => 3-frames/aa (3/6D): O/CA^C (O for distances and CA,C for frames), N/CA^CB (N for dist. and CA,CB for fram.), CB/N^CA (CB for dist. and N/CA for fram.)\n"
        		// "55 => 5-frames/aa: 1:N/CA^C, 2:CA/N^C, 3:C/CA^O, 4:O/CA^C, and 5:CB/N^C (Distance/Frame)\n"
        		"55 => 5-frames/aa (3/6D): 1:CA/N^C, 2:C/CA^O, 4:O/CA^C 4:N/CA^C, and 5:CB/N^C (Distance/Frame)\n"
        		"51 => 5-frames/aa (4D) 1:N/C-1, 2:CA/N, 3:C/CA, 4:O/C, and 5:CB/CA (Distance/Frame)\n"
        		"52 => 2-frames/aa (4D) 1:N/C-1 and 2:O/C (C-1 means previous aa C atom)\n"
        		"53 => 3-frames/aa (4D) 1:N/C-1, 2:O/C, and 3:CB/CA (C-1 means previous aa C atom)\n"
        		"56 => 3-frames/aa (4D) 1:N/CA, 2:O/C, and 3:CB/CA\n"
        		"54 => 4-frames/aa (4D) 1:N/C-1, 2:CA/N, 3: C/CA, and 3:O/C (C-1 means previous aa C atom)\n"
        		"50 => 1-frames/aa (4D) 1:CA/N"
        		,false,10,"int");
        cmd.add( FrameModel );
        ValueArg<int> Dimensions("d","dimensions", "Number of dimensions considered in potential map (3= 3D, 6= 6D, 4= 4D). (Default=6)",false,6,"int");
        cmd.add( Dimensions );

    	// Parse the command line2.
    	cmd.parse(argc,argv);

    	// Getting the command line arguments.
    	strcpy(pdb_file,((temp=Pdb.getValue()).c_str())); // Gets pdb name
    	strcpy(out_file,((temp=OutName.getValue()).c_str())); // Gets pdb name
    	if(SSs.isSet())
    	{
    		strcpy(selected_sss,((temp=SSs.getValue()).c_str())); // Gets selected secondary structures for contacts library generation
    	}
    		selected_sas = Sas.getValue(); // Minimal (+) or Maximal (-) Solvent Accessible Surface to consider contacts during library generation (=0 for all)
    	sas_and = SasAnd.isSet(); // Set true to enable AND logic for SAS, otherwise OR logic
        dimensions = Dimensions.getValue(); // Number of dimensions considered in potential map (3= 3D, 6= 6D).
    	cutoff_specified = CutOff.isSet();
    	cutoff = CutOff.getValue();
        adc_switch = ADC.isSet(); // Set "true" to check interactions using ADC (Atom Distance Criteria). See: Sun and He, PlosONE (2011).
        adc_cutoff = ADCcut.getValue();
    	nosas_switch = NoSAS.isSet();
    	noang_switch = NoAng.isSet();
    	notest_switch = NoTest.isSet();
    	nocont_switch = NoCont.isSet();
    	verb = Verb.getValue();
        reference_stats = RefStats.getValue(); // Values >0 output some statistics about reference maps (only during potential map generation stage)
        wx = WeightX.getValue();
        wy = WeightY.getValue();
        wxy = WeightXY.getValue();
        if(wx != 'O' || wy != 'O')
        	wxy_switch = true; // Set true to enable XY interaction optimization
    	strcpy(wmap_file,((temp=WMap.getValue()).c_str())); // Gets weights map file name
    	wmap_switch = WMap.isSet(); // true if weights map are introduced
        ngauss = NGauss.getValue(); // Number of gaussians for GMM
        fullgauss = FullGauss.getValue(); //True or false to use Full (asymmetric) or Diagonal (spherical) Gaussians in the GMM
        nkm = Nkm.getValue(); // Number of K-Means steps in GMM
        nem = Nem.getValue(); // Number of Expectation Maximization steps in GMM (Maximum-Likelihood)
        resigma = ReSigma.getValue(); // Re-sampling sigma for GMM (normal distribution)
        nre = Nres.getValue(); // Number of resamples for GMM
        dngauss = Dngauss.getValue(); // Number of gaussians increment (delta)
        if(dngauss == 0 )
        	dngauss = ngauss; // Constant predefined number of gaussians (according to ngauss)
        nrepeats = Nrep.getValue(); // Number of repeats
        if(nrepeats <= 0)
        	nrepeats = 1; // the minimum valid value!
        if(ngauss>0)
        	gmm_switch = true;
        gmm_resample = GMMresample.getValue();
        gmm_logp = LogP.getValue();
        if(gmm_logp)
        	gmm_obs = false;
        else
        	gmm_obs = GMMobs.getValue();
        gmm_tryall = TryAll.getValue();

        if(Stride.isSet())
        {
        	strcpy(aux_suffix,((temp=Stride.getValue()).c_str())); // Gets weights map file name
        	stride_switch = true;
        }

        // Mersenne twister's seed (random number generator)
		if(Seed.isSet()) // Fixed seed
			seed = (unsigned int) Seed.getValue(); // Gets seed
		else // Random seed (time initialization)
		{     // Needed to avoid seed repetition between different runs.
			  FILE *fp;
			  unsigned char b[4];
			  int l=0;
			  if ((fp = fopen("/dev/urandom", "r")) == NULL)
			  {
			    fprintf(stderr, "Error! Could not open /dev/urandom for read\n");
			    exit(2);
			  }
			  fread(b,1,4,fp);
			  l |= b[0] & 0xFF;
			  l <<= 8;
			  l |= b[1] & 0xFF;
			  l <<= 8;
			  l |= b[2] & 0xFF;
			  l <<= 8;
			  l |= b[3] & 0xFF;
			  seed = (unsigned int) l;
			  fclose(fp);
		}
		fprintf(stderr,"parseOptions> Parser input: Mersenne Twister's SEED: --seed = %u\n",seed);


		nthreads = NThreads.getValue();
		if(nthreads>omp_get_max_threads() != nthreads == 0)
			nthreads = omp_get_max_threads();
		omp_set_num_threads(nthreads); // Set the number of OpenMP threads to be used
		fprintf(stderr,"parseOptions> Using %d threads from %d available for GMM.\n",nthreads,omp_get_max_threads());

    	strcpy(scells,((temp=NCells.getValue()).c_str())); // Gets array with number of cells per shell
    	int nncells = 1;
    	for(int i=0; i<strlen(scells); i++) // count the number of fields (commas)
    		if(scells[i]==',')
    			nncells++;
    	if(nncells > MAXSHELLS)
    	{
    		fprintf(stderr,"parseOptions> Error, maximum number of shells (%d) exceeded in -n input parameter (%s). Forcing exit!\n",MAXSHELLS,scells);
    		exit(2);
    	}

    	// Reads up to 20 fields
    	int nncells2 = sscanf(scells,"%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d",&ncells[0],&ncells[1],&ncells[2],&ncells[3],&ncells[4],
    			&ncells[5],&ncells[6],&ncells[7],&ncells[8],&ncells[9],&ncells[10],&ncells[11],&ncells[12],&ncells[13],&ncells[14],&ncells[15],
				&ncells[16],&ncells[17],&ncells[18],&ncells[19]);
   		printf("\nNumber of orientational cells per shell: ");
   		print_vector(ncells,nncells);
   		printf("\n");
   		if(nncells!=nncells2)
   		{
   			fprintf(stderr,"Some error found! nncells=%d  and  nncells2=%d. Forcing exit!\n",nncells,nncells2);
   			exit(2);
   		}

    	int nbounds = 1;
   		if(NBounds.isSet())
   		{
   	    	strcpy(sbounds,((temp=NBounds.getValue()).c_str())); // Gets array with number of cells per shell
   	    	for(int i=0; i<strlen(sbounds); i++) // count the number of fields (commas)
   	    		if(sbounds[i]==',')
   	    			nbounds++;
   	    	if(nbounds > MAXSHELLS)
   	    	{
   	    		fprintf(stderr,"parseOptions> Error, maximum number of shells (%d) exceeded in -b input parameter (%s). Forcing exit!\n",MAXSHELLS,sbounds);
   	    		exit(2);
   	    	}
   	    	// Reads up to 20 fields
   	    	int nbounds2 = sscanf(sbounds,"%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f",&br[0],&br[1],&br[2],&br[3],&br[4],
   	    			&br[5],&br[6],&br[7],&br[8],&br[9],&br[10],&br[11],&br[12],&br[13],&br[14],&br[15],
   					&br[16],&br[17],&br[18],&br[19],&br[20]);
   	   		printf("\nRadial shell boundaries: ");
   	   		print_vector(br,nbounds);
   	   		printf("\n");
   	   		if(nbounds!=nbounds2)
   	   		{
   	   			fprintf(stderr,"Some error found! nbounds=%d  and  nbounds2=%d. Forcing exit!\n",nbounds,nbounds2);
   	   			exit(2);
   	   		}
   		}

    	mynorm = Norm.getValue();
        reftype = RefType.getValue();
    	override = OverRide.isSet();
    	mesh_type = MeshType.getValue();
        minr = MinR.getValue(); // Minimum radial distance
        dist2small = Dist2Small.getValue(); // Too-small inter-CA distance to detect poor PDB structures

        if(nncells > 1 && nbounds > 1)
        {
   	    	if(nbounds !=  nncells+1)
   	    	{
   	    		fprintf(stderr,"parseOptions> Error, -n (%d) and -b (%d) number of elements must be compatible (b=n+1). Forcing exit!\n",nncells,nbounds);
   	    		exit(2);
   	    	}
    		fprintf(stderr,"parseOptions> Warning, overriding --nr option (%d) with %d\n",nr,nncells);
        	nr = nncells;
        	mesh_type = 10; // Custom number of cells per shell and boundaries
        }
        else if(nncells > 1  && nbounds <= 1)
        {
    		fprintf(stderr,"parseOptions> Warning, overriding --nr option (%d) with %d\n",nr,nncells);
        	nr = nncells;
        	mesh_type = 11; // Custom number of cells per shell and equal boundaries
        }
        else if(nncells <= 1  && nbounds > 1)
        {
        	nr = NRbins.getValue(); // Number of radial bins
        	mesh_type = 12; // Custom boundaries and the same number of cells per shell
        }
        else
        	nr = NRbins.getValue(); // Number of radial bins

        nchis = NCbins.getValue(); // Number of Cbins
        colbypass = ColByPass.getValue(); // use the "colbypass" column as energy instead of KORP-energy to obtain statistics
        nonbonding = NonBonding.getValue(); // Sequential separation threshold between consecutive residues lower threshold (sij=|i-j|, where i,j are residue indices) to consider contacts as non-bonding (|i-j|>sij).
        nonbonding2 = NonBonding2.getValue(); // Sequential separation between consecutive residues upper threshold (sij=|i-j|, where i,j are residue indices) to consider contacts as bonding (|i-j|<sij).
        bf_specified = BondingFactor.isSet();
        bonding_factor = BondingFactor.getValue(); // Bonding energy factor (typically 0.3)
       	use_bonding = BondingFactor.isSet() || nonbonding2 >= 0;
		each_bonding = EachBonding.isSet(); // Consider each i+nb, i+nb+1, ..., i+nb+bnb, bonding interaction individually.
       	symNB = SymmetryNB.isSet(); // Enable symmetry in Non-Bonding interactions
       	use_ji = UseJI.isSet(); // Enable using j-i specific maps in 3D (ij != ji).
        idlen = IdLen.getValue(); // PDB-ID name length convention... (4 in general or 5 for 3DR bench...)
        scrthr = ScrThr.getValue(); // GDT-TS score cutoff for statistics computation
    	scrcol = ScrCol.getValue(); // PDB score column in input file (eg. 7 is GDT-TS score)
        override_relaxed = OverRideRelaxed.isSet(); // Set True to use Native energy instead of the average energy of the relaxed (near-native) structures.
        tau_switch = Tau.isSet(); // Computes and writes the contacts distribution for a given map. (Equation 12 in ICOSA paper)
        gplot_switch = GPlot.isSet(); // Enable GNUplot output (output *.gp files)
        include_native = IncNat.isSet(); // Set true to consider native structure as decoy for near-native (>scrthr) detection
        disk_switch = Disk.isSet(); // Set true to enable direct dump to disk for contacts binary file
        izero = IZero.getValue(); // interaction specific zero ("xy")
        tzero = TZero.getValue(); // not-specific zero ("all")
        noenergy_switch = NoEnergy.isSet(); // Set True to disable energy-file (_korp.txt or _bypass.txt) output
        disable_byAA = !ByAA.isSet(); // Set False to enable the "byAA" 3D potential maps output (a plain text file 3 times bigger than the binary map)
        use_intra = !NoIntra.isSet(); // Disable intra-chain contacts
        use_inter = !NoInter.isSet(); // Disable inter-chain contacts
		normbydist = !NoNormByDist.isSet(); // Set False to disable Energy normalization by distance shell (OrderAVE's "hidden" normalization)
		fprintf(stdout,"Energy normalization by distance shell (0/1 disabled/enabled): %d\n",normbydist);
		normref = !NoNormRef.isSet(); // Disable reference state normalization, i.e. considering p_ref=1 in Ln(p_obs/p_ref)
		fprintf(stdout,"Reference state normalization (0/1 disabled/enabled): %d\n",normref);


        frame_model = FrameModel.getValue(); // Interaction Frame model (1= AA, 2= AAP, etc...)
		initFrames(frame_model, &mapping); // Frames are initialized in Parser

		sippl_sigma = Sigma.getValue(); // Sippl's sigma
		if(sippl_sigma>=0)
		{
			constant_sigma = true;
			fprintf(stdout,"Constant low-count correction (Sippl's sigma): %.2f\n",sippl_sigma);
		}
		else
		{
			constant_sigma = false;
			sippl_sigma *= -1; // must be positive
			fprintf(stdout,"Variable (i-j dependent) low-count correction (Sippl's sigma). Factor: %.2f\n",sippl_sigma);
		}

		if(KeepContacts.isSet())
		{
			keep_contacts = KeepContacts.getValue(); // Contacts ratio to be considered (set <1.0 to enabled)
			if(keep_contacts > 0.0 && keep_contacts <= 100.0)
				fprintf(stdout,"Contacts percentage to be considered: %.1f %%\n",keep_contacts);
			else
			{
				fprintf(stdout,"Error, wrong contacts percentage to be considered: %.1f %%\n",keep_contacts*100);
				exit(2);
			}
			keep_contacts /= 100.0; // in main code it is a ratio (not a percentage)
		}

		if(Lib.isSet())
    	{
        	strcpy(lib_file,((temp=Lib.getValue()).c_str())); // Gets Contacts library file name
        	makelib_switch = false;
    	}
    	else
    		makelib_switch = true; // Make contacts library

    	if(Map.isSet())
    	{
        	strcpy(map_file,((temp=Map.getValue()).c_str())); // Gets Map file name
        	map_switch = true; // If True, then all previous stages to Map creation are automatically disabled
        	makelib_switch = false; // Set True to enable contacts library creation
    	}

    	if(BetterTargets.isSet())
    	{
    		better_targets = BetterTargets.getValue(); // Threshold to show target ids with better score than such value
    	}

    }
    catch ( ArgException& e )
    {
    	std::cout << "  Error->" << e.error() << " " << e.argId() << std::endl;
    }
}


int main(int argc, char **argv)
{
	time_t ctimer;
	timerReal timer; // Real timer (independent of parallelization)

	srand((unsigned) time(&ctimer)); // Intializes C's simple random number generator

	printf("%s>\n%s> Welcome to KORP, a Knowledge & Orientation-based Residue-level Potential tool v%s\n%s>\n",prog,prog,VERSION,prog);

	printf("%s> EXAMPLES:\n"
			"\t To compute statistics for some other potential using \"--colbypass\" option:\n"
			"\t korp Rosetta41_TMall.txt --idlen 4 --colbypass 27 --notest --nosas -o dfire\n"
			"\t To compute pure GMM potential from contacts library:\n"
			"\t korp asdf -l Pisces2A50c16f10_cont.bin --disk -d 3 --nr 10 -n 20 --ngauss 3 --nkm 10 --nem 10 -o test_3Dr10n20g3\n"
			"\t To compute energies from a pure GMM potential:\n"
			"\t korp casp11dcsel20_TMall.txt --idlen 7 --scrthr 0.5 --noenergy --notest --nosas  -m ~/korp/pisces2Aid50/testAll_3Dr10n20g3_map.bin -o testAll_3Dr10n20g3 --ngauss 1\n"
			"%s>\n",prog,prog);

//	// Reads the STRIDE program (Secondary Structure) output file. Returns the number of residues read. (automatic memory allocation)

	parseOptions(argc,argv);

	// Initialize aminoacids
	init_aminoacids();

	FILE *f_cont = NULL; // Contacts binary file handler
	contact *contacts = NULL; // The huge list of contacts
	long icont = 0; // contact index
	int *xin = NULL; // Number of residues per type (computed during contact list creation)
	float *xi = NULL; // Molar fraction of each amionoacid (computed during contact list creation)
	float mycutoff; // dummy cutoff value

	// Mersenne Twister Seed Initialization
	// Output random float number in the interval 0 <= x < 1, with Random()
	CRandomMersenne *rg; // Mersenne Twister global object
	rg = new CRandomMersenne( seed ); // Seed random number generator



	if(!map_switch && !makelib_switch) // Contacts library provided in binary file format
	{
		printf("%s> Reading contacts library header from file: %s\n",prog,lib_file);
		fflush(stdout);

		if( !(f_cont = fopen(lib_file,"rb") ) )
		{
			printf( "%s> Error, I can't read %s binary file! Forcing exit!\n", prog, lib_file );
			exit(1);
		}

		// Read contacts Header from file in binary format (automatic memory allocation)
		readContactsHeader(f_cont, nintfra, &xi, &mycutoff, &frame_model, &icont);
		fprintf(stdout,"%s> Frame model %d found in %s contact library, using it!\n", prog, frame_model, lib_file);

		initFrames(frame_model, &mapping); // required here as well...

		if(cutoff_specified) // If cutoff was specified by parser, then using it and overriding the one in the contacts file.
		{
			if(cutoff <= mycutoff)
				printf("%s> %ld contacts %.2f A cutoff found in %s, but using %.2f A instead.\n",prog,icont,mycutoff,lib_file,cutoff);
			else
			{
				printf("%s> WARNING! %.2f A cutoff requested but only %.2f found in contacts file, using this later.\n",prog,cutoff,mycutoff);
				cutoff = mycutoff; // Using read cutoff instead of requested one
			}
		}
		else
		{
			cutoff = mycutoff;
			printf("%s> %ld contacts read with %.2f A cutoff, using it!\n",prog,icont,cutoff);
		}
		fflush(stdout);
	}

	FILE *f_map; // Binary potential map file (it includes Mesh info too)
	// Bining range definition
	float maxr; // Maximum value of Rab
	int *scell; // Number of cells in each shell array
	float dchi; // Chi increment per bin [rad] (Some day this may vary with mesh...)
	mesh **meshes; // Mesh data structures array

	if(map_switch) // Potential map provided
	{
		// Opening Map file (if necessary)
		printf("%s> Reading data from input potential map file: %s\n",prog,map_file);
		// Open for reading map file
		if( !(f_map = fopen(map_file,"rb") ) )
		{
			printf( "%s> Error, I can't read %s binary file! Forcing exit!\n", prog, map_file );
			exit(1);
		}

		// Read header data into map file (common to Binned maps and GMM)
		float dummybf;
		readMapHeader(f_map, &dimensions, &cutoff, &frame_model, &nonbonding, &nonbonding2, &dummybf, &ngauss, &fullgauss, &use_ji, &each_bonding);

		maxr = cutoff; // Maximum value of Rab

		if(nonbonding2 >= 0) // Trick to trigger Bonding/Non-bonding energy maps
			use_bonding = true;
		else
			use_bonding = false;

		if(!bf_specified) // use file's bonding_factor if parser's bonding_factor was not provided
			bonding_factor = dummybf; // map's bonding factor

        if(ngauss>0)
        	gmm_switch = true;

		fprintf(stdout,"%s> dimensions= %d  cutoff= %.3f  Frame model %d  nb= %d  nb2= %d  use_bonding= %d  bonding_factor= %.3f  ngauss= %d  fullgauss= %d  useJI= %d  each_bonding= %d found in %s map.\n",
				prog, dimensions, cutoff, frame_model, nonbonding, nonbonding2, use_bonding, bonding_factor, ngauss, fullgauss, use_ji, each_bonding, map_file);
		initFrames(frame_model, &mapping); // Frame model initialization

		// Get raw meshes from binary FILE (automatic memory allocation)
		if(dimensions != 4) // If non Order_AVE's (non 4D)
		{
			printf("%s> Reading raw meshes from %s\n",prog,map_file);
			meshes = readMeshes(f_map, &nr, br, &scell );
			ncells[0] = scell[nr-1]; // Number of cells in the "cutoff" shell
		}
		else
		{
			// Read Order_AVE's radial boundaries and number or radial, alpha, beta, or gamma bins
			printf("%s> Reading 4D mesh from %s\n",prog,map_file);
			readMeshOA(f_map, &nr, br, ncells, &nchis);
			printf("%s> nr= %d  nab= %d  ng= %d\n",prog,nr,ncells[0],nchis);
		}
		// the other parameters have been read above...
		minr = br[0]; // Set "minr"

		// Getting "nchis" form Map file
		printf("%s> Current potential map is %dD and frame model %d (parser input overridden by map)\n",prog,dimensions,frame_model);
	}

	// Initialize 1-letter code into ASCII-code indices (fast trick ;-)
	char *iaa; // Given a residue unique identifier (an integer number 1 byte long) it returns the corresponding residue index in mapping
	iaa = (char *) malloc( sizeof(char) * 256);
	for(int i=0; i<256; i++)
		iaa[i] = -1; // Initialization (if iaa[i] == -1, then the residue is not mapped)
	for(int i=0; i<nintres; i++)
		iaa[ aas[i] ] = i;
	for(int i=0; i<256; i++)
		fprintf(stderr,"%d ",iaa[i]);
	fprintf(stderr,"\n");

	// Correspondence between One-letter code and our internal enumeration scheme
	// This: A C D E F G H I K L M N P Q R S T V W Y
	char aa2i[256]; // One-letter AA code to our aa-index (fast)
	for(int i=0; i<256; i++)
		aa2i[i] = -1; // initialization
	for(int i=0; i<nintfra; i++)
	{
		aa2i[ AA[i].aa_name1 ] = i; // establish correspondence
		fprintf(stderr,"%c ",AA[i].aa_name1);
	}
	fprintf(stderr,"\n");

	int npdbs; // Total number of PDB files to be processed
	char **pdbids; // PDB-IDs list
	pdbids = (char **) malloc( sizeof(char *) );
	char *pdbchs; // PDB chain-IDs list
	pdbchs = (char *) malloc( sizeof(char) * 2 );
	pdbchs[0] = '\0';
	char **targetids; // Target PDB-IDs list
	targetids = (char **) malloc( sizeof(char *) );
	int overridden = 0; // Number of overridden PDBs

	// Initializations required for Benchmarking and Statistics (Z-scores, Near-Native selection from Decoys, etc...)
	char *pdbtype; // Array of PDB types: 'D' decoy, 'N' native, 'R' relaxed
	pdbtype = (char *) malloc( sizeof(char) );
	float *pdbscr; // Array of PDB scores (RMSD, TMscore, GDT-TS, etc... specified by "scrcol")
	pdbscr = (float *) malloc( sizeof(float) );
	float *pdbbypass; // Array of PDB bypassed energy (typically ICOSA)
	pdbbypass = (float *) malloc( sizeof(float) );
	int *pdbindex; // Array with PDB target index (all decoys, native-like, and native will have the same index)
	pdbindex = (int *) malloc( sizeof(int) );
	float **decoysener; // Array of arrays ([targets][decoy_energies]) with the energies of all decoys for each target.
	decoysener = (float **) malloc( sizeof(float *) );
	float **decoysscr; // Array of arrays ([targets][decoy_scores]) with the scores of all decoys for each target.
	decoysscr = (float **) malloc( sizeof(float *) );
	int *ndecoys; // Array with the number of decoys for each target
	ndecoys = (int *) malloc( sizeof(int) );
	int decoymax=0; // Maximum number of decoys per target
	int relaxmax=0; // Maximum number of relaxed structures per target
	int ndecoy=0; // Current number of decoys for current target
	int nrelax=0; // Current number of relaxed structure (near-native)
	int nnative=0; // Current number of native structures (it should be 1 always, control)
	int ntarget=0; // Current number of target

	// Detecting run mode (single- or multi-PDB) by input file extension.
	if(strncmp(pdb_file+strlen(pdb_file)-4,".pdb",4) == 0)
	{
		printf("%s> Single input PDB file detected!\n",prog);
		npdbs=1; // Just one single PDB
		pdbids[0] = pdb_file; // then, the PDB-IDs list is just one ID
	}
	else
	{
		if(makelib_switch || map_switch || colbypass>0)
		{
			printf("%s> Text file input detected! (Multiple PDB input files)\n",prog);

			// Read input text file with PDB file names to be processed
			FILE *f_in;
			f_in	= fopen(pdb_file,"r");		// Read input file
			if(f_in == NULL)					// If problem with opening file...
			{
				fprintf(stderr,"%s> Input file %s could not be opened...\nrcd>\n",prog,pdb_file);
				exit(1);
			}									// File opening check passed...

			char myline[1024];
			int nscan = 0;
			npdbs = 0;

			char fmt[256]="%s";
			if(map_switch || colbypass > 0)
			{
				for(int i=0; i<scrcol-2; i++)
					strcat(fmt, " %*s"); // to get Score column from input file
				strcat(fmt, " %f");
			}
			else
				strcat(fmt, " %c");

			fprintf(stderr,"fmt= %s\n",fmt);

			char fmt2[256]="\0";
			if(colbypass > 0)
			{
				for(int i=0; i<colbypass-1; i++)
					strcat(fmt2, " %*s"); // to get Score column from input file
				strcat(fmt2, " %f");
				fprintf(stderr,"fmt2= %s\n",fmt2);
			}

			char pdbold[10]; // Old PDB-ID

			while( fgets(myline,1024,f_in) )
			{
				if(myline[0] != '#')
				{
					// Memory allocations...
					if( !( pdbids = (char **) realloc( pdbids, sizeof(char *) * (npdbs+1) ) ) )
					{
						fprintf(stderr,"%s> Memory for Input PDB list can't be allocated! Forcing exit!\n\n",prog);
						exit(1);
					}
					if( !( pdbchs = (char *) realloc( pdbchs, sizeof(char) * (npdbs+2) ) ) )
					{
						fprintf(stderr,"%s> Memory for Input Chain-ID list can't be allocated! Forcing exit!\n\n",prog);
						exit(1);
					}

					pdbids[npdbs] = (char *) malloc( sizeof(char) * NAMESIZE );

					if(map_switch || colbypass>0)
					{
						if( !( pdbscr = (float *) realloc( pdbscr, sizeof(float) * (npdbs+1) ) ) )
						{
							fprintf(stderr,"%s> Memory for Input PDB Scores list can't be allocated! Forcing exit!\n\n",prog);
							exit(1);
						}
						if( !( pdbtype = (char *) realloc( pdbtype, sizeof(char) * (npdbs+1) ) ) )
						{
							fprintf(stderr,"%s> Memory for Input PDB Types list can't be allocated! Forcing exit!\n\n",prog);
							exit(1);
						}
						if( !( pdbindex = (int *) realloc( pdbindex, sizeof(int) * (npdbs+1) ) ) )
						{
							fprintf(stderr,"%s> Memory for Input PDB target indices list can't be allocated! Forcing exit!\n\n",prog);
							exit(1);
						}
						nscan = sscanf(myline,fmt, pdbids[npdbs],&pdbscr[npdbs]);

						if(colbypass > 0)
						{
							if( !( pdbbypass = (float *) realloc( pdbbypass, sizeof(float) * (npdbs+1) ) ) )
							{
								fprintf(stderr,"%s> Memory for Input PDB bypassed energies list can't be allocated! Forcing exit!\n\n",prog);
								exit(1);
							}
							sscanf(myline,fmt2, &pdbbypass[npdbs]);
						}
					}
					else
					{
						nscan = sscanf(myline,fmt, pdbids[npdbs], &pdbchs[npdbs]);
						if(nscan==1)
							pdbchs[npdbs] = '*'; // If no chain was specified, then use all chains
						pdbchs[npdbs+1] = '\0';
					}

					if(map_switch || colbypass>0)
					{
						if(npdbs==0) // Initialize Old-PDB with current PDB-ID
						{
							strncpy(pdbold,pdbids[npdbs],idlen);
							pdbold[idlen]='\0';

							targetids[0] = (char *) malloc( sizeof(char) * (idlen+1) );
							strncpy(targetids[0],pdbids[0],idlen);
							targetids[0][idlen] = '\0';
						}
						else
						{
							if( strstr(pdbids[npdbs], pdbold) == NULL ) // If Old PDB is not found, then it is new :-)
							{
								decoysener[ntarget] = (float *) malloc(sizeof(float)*ndecoy); // Allocate array of arrays of decoy-energy for each target
								decoysscr[ntarget] = (float *) malloc(sizeof(float)*ndecoy); // Allocate array of arrays of decoy-energy for each target
								ndecoys[ntarget] = ndecoy; // Store number of decoys per target, each target may have a different number of decoys.

								ntarget++; // updates target counter

								if( !( decoysener = (float **) realloc( decoysener, sizeof(float *) * (ntarget+1) ) ) )
								{
									fprintf(stderr,"%s> Memory for Decoys Energy can't be allocated! Forcing exit!\n\n",prog);
									exit(1);
								}
								if( !( decoysscr = (float **) realloc( decoysscr, sizeof(float *) * (ntarget+1) ) ) )
								{
									fprintf(stderr,"%s> Memory for Decoys Score can't be allocated! Forcing exit!\n\n",prog);
									exit(1);
								}
								if( !( ndecoys = (int *) realloc( ndecoys, sizeof(int) * (ntarget+1) ) ) )
								{
									fprintf(stderr,"%s> Memory for Number of Decoys array can't be allocated! Forcing exit!\n\n",prog);
									exit(1);
								}

								if( !( targetids = (char **) realloc( targetids, sizeof(char *) * (ntarget+1) ) ) )
								{
									fprintf(stderr,"%s> Memory for Targets list can't be allocated! Forcing exit!\n\n",prog);
									exit(1);
								}
								targetids[ntarget] = (char *) malloc( sizeof(char) * (idlen+1) );
								strncpy(targetids[ntarget],pdbids[npdbs],idlen);
								targetids[ntarget][idlen] = '\0';

								if(ndecoy > decoymax)
									decoymax = ndecoy; // Store the maximum number of decoys
								if(nrelax > relaxmax)
									relaxmax = nrelax; // Store the maximum number of relaxed structures
								if(nnative != 1)
								{
									fprintf(stderr,"%s> %d native structures found but only 1 required for %s target. Forcing exit!",prog,nnative,pdbold);
									exit(1);
								}
								ndecoy = 0; // reset counter
								nrelax = 0; // reset counter
								nnative = 0; // reset counter

								// Update Old PDB-ID
								strncpy(pdbold,pdbids[npdbs],idlen);
								pdbold[idlen]='\0';
							}

							pdbindex[npdbs] = ntarget; // Stores correspondence between targets and input PDBs
						}

						if( strstr(pdbids[npdbs], "rx") != NULL ) // If Near-Native (relaxed)
						{
							pdbtype[npdbs] = 'R';
							nrelax++;
						}
						else if( strstr(pdbids[npdbs], "_") != NULL ) // If Decoy
						{
							pdbtype[npdbs] = 'D';
							ndecoy++;
						}
						else
						{
							pdbtype[npdbs] = 'N'; // Native
							nnative++;
						}
					}

					if(nscan == 0)
					{
						fprintf(stderr,"Sorry, unable to read input PDB file name. Forcing exit!\n");
						exit(1);
					}
					npdbs++;
				}
			}
			if(map_switch || colbypass>0)
			{
				decoysener[ntarget] = (float *) malloc(sizeof(float)*ndecoy); // Allocate array of arrays of decoy-energy for each target
				decoysscr[ntarget] = (float *) malloc(sizeof(float)*ndecoy); // Allocate array of arrays of decoy-energy for each target
				ndecoys[ntarget] = ndecoy; // Store number of decoys per target, each target may have a different number of decoys.
				ntarget++; // updates target counter
			}

			if(!map_switch)
				fprintf(stdout, "Selected %d chains:\n%s\n", strlen(pdbchs), pdbchs);

			if(!notest_switch)
			{
				printf("%s> Testing the %d PDBs found in %s\n", prog, npdbs, pdb_file);
				for(int i=0; i<npdbs; i++)
				{
					Macromolecule *pdb = new Macromolecule( pdbids[i] );
					pdb->readPDB( pdbids[i] );
					if(verb > 0)
						printf("%s> Testing file %4d %s -->", prog, i+1, pdbids[i]);
					else
						printf("\r%s> Testing file %4d %s -->", prog, i+1, pdbids[i]);
					if(pdb->format_residues(false,model) > 0)
					{
						if(override)
						{
							fprintf(stderr,"%s> Warning, missing atom(s) present in %s !!! Exit overridden!\n", prog, pdbids[i] );
							overridden++; // count overridden
						}
						else
						{
							fprintf(stderr,"%s> Error, missing atom(s) present in %s !!! Forcing exit!\n", prog, pdbids[i] );
							exit(1);
						}
					}
					else
						printf(" N,CA,C OK! ");
					if(verb > 0)
						printf("\n");

					// Testing chain existence
					// Select chain
					Chain *ch;
					pdbIter *iter_ch;
					int sel_Ch=-1;
					iter_ch = new pdbIter( pdb ); // iters current protein

					// Getting chain number
					if(!(pdbchs[i] == '-' || pdbchs[i] == '*')) // By default, an '*' or '-' must be provided ALWAYS in the chain field!
						for( iter_ch->pos_chain = 0; !iter_ch->gend_chain(); iter_ch->next_chain() )
						{
							ch = iter_ch->get_chain();
							if (pdbchs[i]==ch->getName()[0])
							{
								sel_Ch=iter_ch->pos_chain ; // Get chain-id
								break;
							}
						}
					if (sel_Ch==-1) // If not found, then get the first chain.
					{
						iter_ch->pos_chain = 0;
						ch = iter_ch->get_chain();
						printf("Chain %c not-found! Using %c instead.\n",pdbchs[i],ch->getName()[0]);
						pdbchs[i] = ch->getName()[0];
					}
					else
						printf("Chain %c found!\n", pdbchs[i]);

					delete iter_ch;
					delete pdb;
				}
				printf("\r%s> %d PDB files with missing atoms from the %d files tested!                          \n", prog, overridden, npdbs);
				printf("%s> Finished testing! Exit!\n",prog);
				exit(0);
			}
		}
	}

	// Generate or retrieve Contacts
	if(!map_switch && colbypass==0)
	{
		if(makelib_switch) // Contacts Library generation mode (generate contacts)
		{
			// contactPDB*() only write to the file opened by --disk: nothing fills "contacts" in memory.
			if(!disk_switch)
			{
				fprintf(stderr,"%s> Error, --disk is mandatory to generate a contacts library! Forcing exit!\n",prog);
				exit(1);
			}

			printf("%s> Each contact size is %d bytes\n",prog,sizeof(contact));

			if(disk_switch) // Direct dump to disk for contacts binary file
			{
				// Open map file for writing (here header will be written)
				sprintf(temp,"%s_cont.bin",out_file);

				// Create an empty binary file and open it for update (both for input and output).
				// If a file with the same name already exists its contents are discarded and the file is treated as a new empty file.
				if( !(f_cont = fopen(temp,"wb+") ) )
				{
					printf( "%s> Error, I can't write into %s binary file! Forcing exit!\n", prog, temp );
					exit(1);
				}

				xin = (int *) malloc( sizeof(int) * nintfra);
				xi = (float *) malloc( sizeof(float) * nintfra );
				for(int i=0; i<nintfra; i++)
				{
					xin[i] = 0; // Initialization
					xi[i] = 0.0;
				}

				writeContactsHeader(f_cont, xi, cutoff, frame_model, nintfra, icont);

				printf("%s>\n%s> Writing the Binary contacts file %s on-the-fly!\n",prog,prog,temp);
				fflush(stdout);
			}

			// MAIN LOOP HERE...
			int num_res=0; // Number of residues for current PDB
			int nhelix=0; // Current number of residues in Alpha-Helix (H)
			int nsheet=0; // Current number of residues in Beta-sheet (E)
			int ncoil=0; // Current number of residues in Coils (C)
			int nturn=0; // Current number of residues in Turns (T)
			int nbridge=0; // Current number of residues in Bridges (B)
			int n310hex=0; // Current number of residues in 3-10-Helix (G)
			int tnum_res = 0; // total number of residues counter
			int thelix = 0; // total number of residues in helices
			int tsheet = 0; // total number of residues in sheets
			int tcoil=0; // total number of residues in coils
			int tturn=0; // total number of residues in Turns (T)
			int tbridge=0; // total number of residues in Bridges (B)
			int t310hex=0; // total number of residues in 3-10-Helix (G)
			overridden = 0;
			int nmiss;
			int ncont; // Number of contacts for current protein
			Macromolecule *pdb=NULL;
			char *ss = NULL; // Secondary Structure array (one-lette code)
			float *sas = NULL; // Solvent Accessible Surface per residue
			for(int ipdb=0; ipdb<npdbs; ipdb++) // Screen supplied PDBs
			{
				printf("%s> %5d) Processing chain %c from PDB %s\n",prog,ipdb+1,pdbchs[ipdb],pdbids[ipdb]);

				// Load and format residues only for first or different PDBs (more efficient)
				if(ipdb == 0 || strcmp(pdbids[ipdb],pdbids[ipdb-1]) != 0) // If first or current and previous PDBs are not the same
				{
					// Avoid massive memory leakage...
					if(ipdb > 0)
						delete pdb;
					if(ss != NULL)
						free(ss);
					if(sas != NULL)
						free(sas);

					// Read pdb
					pdb = new Macromolecule();
					pdb->readPDB( pdbids[ipdb] );

					// Delete hetero-atoms
					printf( "%s> Deleting Hetero-atoms (if any)...\n", prog );
					pdb->delete_heteros();

					if(verb>0)
						pdb->info(stdout);
					num_res = pdb->get_num_fragments(); // Accumulate total number of residues
					printf("%s> Read %d atoms and %d residues from %s\n",prog,pdb->get_num_atoms(),num_res,pdbids[ipdb]);

					// Formatting residues order and checking  missing atoms
					printf( "%s> Formatting residues order and checking for missing atoms according to cg-model %d\n",prog, model);
					if( (nmiss = pdb->format_residues(false,model)) > 0) // If missing atoms...
					{
						fprintf(stderr,"%s> Warning! %d missing atom(s)!!! Skipping this PDB file!\n", prog, nmiss);
						continue; // check this!
					}

					// Load STRIDE (Secondary Structure) data (automatic memory allocation)
					if(stride_switch)
					{
						strncpy(temp2, pdbids[ipdb], strlen(pdbids[ipdb])-4);
						temp2[strlen(pdbids[ipdb])-4] = '\0';
						sprintf(temp,"%s%s", temp2, aux_suffix);
						printf("%s> Reading SS and SAS from %s\n", prog, temp);
						int stride_nres = read_stride(temp, &ss, &sas);  // Number of residues read by STRIDE
						if(num_res != stride_nres) // Some cross-checking
						{
							fprintf(stdout,"Error, different number of residues between PDB (%s %d) and STRIDE (%s %d) files. Forcing exit!\n",pdbids[ipdb],num_res,temp,stride_nres);
							exit(2);
						}
					}
					else // Use our in-house routine to compute Secondary Structures
						ss = pdb->secondary_structure(true); // (H=helix, E=strand, C=coil)
					// MON: and SAS ???
				}

				// Compute contacts for given PDB structure and some SS statistics (automatic memory allocation)
				if(dimensions==4) // Order_AVE-like
				{
					ncont = contactPDB_OA(pdb, f_cont, cutoff, iaa, mapping, nintres, xin, pdbchs[ipdb], ss, sas, use_intra, use_inter);
				}
				else
				{
					if(adc_switch)
						// ADC (Atomic Distance Criteria)
						ncont = contactPDB_ADC(pdb, f_cont, cutoff, adc_cutoff, &nhelix, &nsheet, iaa, mapping, nintres, xin, pdbchs[ipdb], true, false, use_intra, use_inter);
					else
						// Inter-frame distance criteria (simple cutoff)
						ncont = contactPDB(pdb, f_cont, cutoff, &nhelix, &nsheet, iaa, mapping, nintres, xin, pdbchs[ipdb], ss, sas, use_intra, use_inter);
				}

				if(ncont == 0 )
				{
					fprintf(stderr,"%s> Warning, 0 contacts in %s PDB. Overriding!\n", prog, pdbids[ipdb]);
					overridden++; // count overridden
				}
				else
					icont += ncont; // counting the total number of contacts

				nhelix = 0;
				nsheet = 0;
				ncoil = 0;
				nturn = 0;
				nbridge = 0;
				n310hex = 0;
				for(int i=0; i<num_res; i++)
				{
					if(ss[i] == 'H')
						nhelix++;
					else if(ss[i] == 'E')
						nsheet++;
					else if(ss[i] == 'C')
						ncoil++;
					else if(ss[i] == 'T')
						nturn++;
					else if(ss[i] == 'B')
						nbridge++;
					else if(ss[i] == 'G')
						n310hex++;
				}

				printf("%s> %s SS [%%]: %5.1f Helix, %5.1f Sheet, %5.1f Coil, %5.1f Turn, %5.1f Bridge, %5.1f Helix3/10, and %5.1f %% Rest\n",prog,
						pdbids[ipdb], 100*((float)nhelix/num_res), 100*((float)nsheet/num_res), 100*((float)ncoil/num_res),
						100*((float)nturn/num_res), 100*((float)nbridge/num_res), 100*((float)n310hex/num_res),
						100-100*((float)(nhelix+nsheet+ncoil+nturn+nbridge+n310hex)/num_res));

				// Accumulate totals here!
				tnum_res += num_res;
				thelix += nhelix;
				tsheet += nsheet;
				tcoil += ncoil;
				tturn += nturn;
				tbridge += nbridge;
				t310hex += n310hex;
			}

			// Computing mol fractions
			int txin=0; // MON, this should be "long"
			for(int i=0; i<nintfra; i++)
				txin += xin[i];
			printf("%s> Total number of interacting frames = %d\n",prog,txin);
			printf(  "%s> Frame IDs     = ",prog);
			print_vector(fras,nintfra,6);
			printf("\n%s> Residue count = ",prog);
			print_vector(xin,nintfra,6);
			for(int i=0; i<nintfra; i++)
				xi[i] = (float) xin[i] / (float) txin;
			printf("\n%s> Molar fraction= ",prog);
			print_vector(xi,nintfra,6,4);
			printf("\n%s>\n",prog);

			if(overridden>0)
				fprintf(stderr,"%s>\n%s> WARNING! %d PDB files overridden with zero contacts!\n", prog, prog, overridden );

			// Open output file
			FILE *f_out;
			if(!nocont_switch && !disk_switch)
			{
				sprintf(temp,"%s_cont.txt",out_file);
				if( !(f_out = fopen(temp,"w") ) )
				{
					printf( "%s> Error, I can't create %s file! Forcing exit!\n", prog, temp );
					exit(1);
				}
				printf("%s> Raw contacts file output: %s\n",prog,temp);

				print_contacts(f_out, contacts, icont, true); // Prints into "f" file-handle all contact information in the "ncont" contacts

				fclose(f_out); // Close raw contacts file
			}

			// Showing some Total Statistics...
			printf("%s>\n%s> TOTAL_________________________________________________________________________\n",prog,prog);
			printf("%s> The %d residues from %d PDBs were processed.\n",prog, tnum_res, npdbs);
			printf("%s> Total SS [%%]: %5.1f Helix, %5.1f Sheet, %5.1f Coil, %5.1f Turn, %5.1f Bridge, %5.1f Helix3/10, and %5.1f Rest\n",prog,
					100*((float)thelix/tnum_res), 100*((float)tsheet/tnum_res), 100*((float)tcoil/tnum_res),
					100*((float)tturn/tnum_res), 100*((float)tbridge/tnum_res), 100*((float)t310hex/tnum_res),
					100-100*((float)(thelix+tsheet+tcoil+tturn+tbridge+t310hex)/tnum_res));
			printf("%s> %d contacts found among %d frames (%.1f/residue at %.0f A cutoff).\n",prog,icont,txin,(float)icont/tnum_res,cutoff);
			printf("%s> Total memory used for contacts: %ld bytes (%.1f MB)\n", prog, sizeof(contact)*icont, (float)sizeof(contact)*icont/powf(2,20));

			// Write the Binary contacts file
			sprintf(temp,"%s_cont.bin",out_file);
			if(disk_switch) // Direct dump to disk for contacts binary file
			{
				fseek( f_cont, 0, SEEK_SET ); // Reset file handler to begin of file
				writeContactsHeader(f_cont, xi, cutoff, frame_model, nintfra, icont); // Write header again... Now we have the final number of contacts "icont"
				fclose(f_cont);
				printf("%s>\n%s> %ld contacts with a %.2f A cutoff written into %s\n",prog,prog,icont,cutoff,temp);
				fflush(stdout);
			}
			else
			{
				printf("%s>\n%s> Writing the Binary contacts file: %s ",prog,prog,temp);
				fflush(stdout);
				writeContacts(temp, contacts, xi, cutoff, frame_model, nintfra, icont);
				printf(" %ld contacts with a %.2f A cutoff written\n",icont,cutoff);
				fflush(stdout);
			}

			exit(0); // We usually calculate contacts library first, and then the map...
		}
		// Mon: Is this required anymore?
		else // Contacts library provided in binary file format
		{
			printf("\n%s> Molar fraction   = ",prog);
			print_vector(xi,nintfra,6,4);
			printf("\n%s>\n",prog);
		}
	}
	// At this point contact library has been created

	printf("%s>\n%s> Frames ID     = ",prog,prog);
	print_vector(fras,nintfra,6);
	printf("\n%s>\n",prog);

	// This AA maps have to be here (outside main for-loops)
	float **aamaps3Df=NULL; // 3D [r(1D) + thetaA,psiA(2D)] maps
	float ****aamapsf=NULL; // Non-bonding 6D Float Map for each complete 6D map

	//
	// MESHes generation stage
	//
	int tcells = 0; // Total number of 3D cells per X-Y interaction map (all shells)
	int tcells6D = 0; // Total number of 6D cells per X-Y interaction map (all shells)

	// MON: This may change for easy adding i+1, i+2, etc. independent bonding maps some day...
	int nslices=1; // Total number of interaction maps/data. Some day it will be easy adding i+1, i+2, etc. independent bonding maps.
	int nsmaps; // Number of independent maps (0= Non-bonding, 1= Bonding), when many bonding are considered it must be increased accordingly
	fmapping[0] = 1.0; // Non-Bonding always 1.0 (as reference point)
	if(each_bonding) // Consider each i+nb, i+nb+1, ..., i+nb+bnb, bonding interaction individually.
	{
		nslices = 1 + nonbonding2 - nonbonding; // |i-j| > nb to be considered, and |i-j| > bnb for non-bonding
		for(int x=1; x<nslices; x++)
			fmapping[x] = bonding_factor;
	}
	else // All i+nb, i+nb+1, ..., i+nb+bnb, bonding interactions are considered at the same time.
	{
		if(use_bonding)
		{
			nslices = 2; // 0= non-bonding and 1= bonding
			fmapping[1] = bonding_factor; // Bonding factor
		}
		else
			nslices = 1; // 0= non-bonding
	}

	nsmaps = nslices; // nsmaps is required for bonding/nonbonding handling...
	if(dimensions == 3 && use_ji) // in this case, the number of maps is doubled
		nslices *= 2;

	float *******maps3D; // KORP xy-ij-3D energy Map (the full potential map)
	float *********maps6D; // Non-bonding KORP xy-ij-6D energy Map (the full potential map)
	maps3D = (float *******) malloc( sizeof(float ******) * nslices);
	maps6D = (float *********) malloc( sizeof(float ********) * nslices);
	// Order_AVE's 4D maps have the same dimensionality as 6D maps... using them!

	// Statistics of the number of gaussians (if screening enabled)
	int *avg_ng;
	avg_ng = (int *) malloc( sizeof(int) * (nft*nft * nintfra*nintfra * nslices + nft*nft*nslices) );

	fprintf(stdout,"%s> nslices= %d  nsmaps= %d\n",prog,nslices,nsmaps);

	field<gmm_diag> refgmmd(nft*nft, nslices); // Using Armadillo's "Fields" to store Diagonal GMMs
	field<gmm_full> refgmmf(nft*nft, nslices); // Using Armadillo's "Fields" to store Full GMMs
	field<gmm_diag> gmmd(nft*nft, nintfra*nintfra, nslices); // Using Armadillo's "Fields" to store Diagonal GMMs
	field<gmm_full> gmmf(nft*nft, nintfra*nintfra, nslices); // Using Armadillo's "Fields" to store Full GMMs

	float dab; // Alpha or Beta angles increment (Order_AVE)

	// Defining "cutoff", "nr" (Number of radial bins), "br" (Boundaries of distance A-B), etc...
	if(colbypass==0)
	{
		if(!map_switch) // Potential map not provided, then making maps protocol
		{
			// Open map file for writing (here header will be written)
			sprintf(temp,"%s_map.bin",out_file);
			printf("%s> Computing potential map data and dump it into the output map file: %s\n",prog,temp);
			if( !(f_map = fopen(temp,"wb") ) )
			{
				printf( "%s> Error, I can't write into %s binary file! Forcing exit!\n", prog, temp );
				exit(1);
			}

			maxr = cutoff; // Mon: we should substitute cutoff by maxr later, or viceversa...
			dchi = 2*M_PI/nchis; // Chi (or Gamma for Order_AVE) increment per bin [rad] (Some day this may vary with mesh...)

			if(dimensions == 4) // Order_AVE
			{
				dab = M_PI / ncells[0]; // Alpha or Beta angles increment (Order_AVE)
				for(int i=0; i<=nr; i++)
					br[i] = (float)i * (maxr-minr)/(float)nr + minr;
				printf("%s>\n%s> Order_AVE's meshing scheme: %d cells per shell, %d bins between %.2f and %.2f A distances, dchi= %.3f, dab= %.3f\n",prog,prog,ncells[0],nr,minr,maxr,dchi,dab);
			}
			else
			{
				// Different options to define "cutoff", "nr" (Number of radial bins), "br" (Boundaries of distance A-B), etc...
				switch(mesh_type)
				{
				case 0:
					// Constant bining in Rab-dimension (lower boundaries arrays)
					printf("%s>\n%s> Meshing scheme: Constant number cells per spherical-shell (%d), %d bins between %.2f and %.2f A distances.\n",prog,prog,ncells[0],nr,minr,maxr);
					for(int i=0; i<=nr; i++)
						br[i] = (float)i * (maxr-minr)/(float)nr + minr;
					// Number of cells within each shell
					scell = (int *) malloc( sizeof(int) * nr );
					for(int i=0; i<nr; i++)
						scell[i] = ncells[0]; // Constant number of cells
					break;

				case 1:
				{
					// Computing the number of shells (nr)
					float acell = 4*M_PI*maxr*maxr/ncells[0];
					float lcell = sqrtf(acell); // Length of the approximate cubic volume
					printf("%s>\n%s> Meshing scheme: Spherical shells of %d equal areas of %.2f A2 (%.2f A side) quasi-equal-cubes:\n",prog,prog,ncells[0],acell,lcell);
					float nrf = (maxr-minr)/lcell;
					nr = (int)roundf(nrf); // Number of radial bins

					printf("%s> Number of radial bins %.2f A long between %.1f and %.1f A: %d (%.3f)\n",prog,lcell,maxr,minr,nr,nrf);
					minr = maxr - nr*lcell;
					printf("%s> Minimum radius needs to be redefined: %.1f\n",prog,minr);

					// Constant bining in Rab-dimension (lower boundaries arrays)
					for(int i=0; i<=nr; i++)
						br[i] = i * (maxr-minr)/nr + minr;

					// Computing Number of cells within each shell
					printf("%s> Adjusting the number of cells per shell to keep cells quasi-equal and quasi-cubic...\n",prog);
					scell = (int *) malloc( sizeof(int) * nr );
					for(int i=0; i<nr; i++)
						scell[i] = (int) roundf(ncells[0] * powf(br[i+1]/br[nr],2));
					break;
				}
				case 10: // Custom number of cells per shell and boundaries
					printf("%s>\n%s> Meshing scheme: Custom number of cells per spherical-shell.\n",prog,prog);
					// Number of cells within each shell
					scell = (int *) malloc( sizeof(int) * nr );
					for(int i=0; i<nr; i++)
						scell[i] = ncells[i]; // Custom number of cells
					break;

				case 11: // Custom number of cells per shell and equal boundaries
					printf("%s>\n%s> Meshing scheme: Custom number of cells per spherical-shell.\n",prog,prog);
					// Number of cells within each shell
					scell = (int *) malloc( sizeof(int) * nr );
					for(int i=0; i<nr; i++)
						scell[i] = ncells[i]; // Custom number of cells
					// Constant bining in Rab-dimension (lower boundaries arrays)
					for(int i=0; i<=nr; i++)
						br[i] = (float)i * (maxr-minr)/(float)nr + minr;
					break;

				case 12: // Custom boundaries and the same number of cells per shell
					printf("%s>\n%s> Meshing scheme: Custom number of cells per spherical-shell.\n",prog,prog);
					// Number of cells within each shell
					scell = (int *) malloc( sizeof(int) * nr );
					for(int i=0; i<nr; i++)
						scell[i] = ncells[0]; // Constant number of cells
					// Constant bining in Rab-dimension (lower boundaries arrays)
					break;
				}
			}

			// Write header data into map file (common to Binned maps and GMM)
			writeMapHeader(f_map,dimensions,cutoff,frame_model,nonbonding,nonbonding2,bonding_factor,ngauss,fullgauss,use_ji,each_bonding);
			fprintf(stdout,"writeMapHeader> dimensions= %d  cutoff= %f  frame_model= %d  nonbonding=%d  nonbonding2= %d  bonding_factor= %f  ngauss= %d  fullgauss=%d  use_ji=%d  each_bonding=%d\n",dimensions,cutoff,frame_model,nonbonding,nonbonding2,bonding_factor,ngauss,fullgauss,use_ji,each_bonding);

			if(dimensions != 4) // Non Order_AVE
			{
				// Create meshes
				meshes = meshesSphere(nr, scell, dchi); // Equal area meshing of the unit sphere. (Automatic memory allocation)
				// Write mesh data into map file
				writeMeshes(f_map,meshes,nr,br,scell,dchi);
			}
			else
			{
				// Read Order_AVE's radial boundaries and number or radial, alpha, beta, or gamma bins
				printf("%s> Writing 4D mesh into %s\n",prog,map_file);
				printf("%s> nr= %d  nab= %d  ng= %d\n",prog,nr,ncells[0],nchis);
				writeMeshOA(f_map, nr, br, ncells[0], nchis);
			}

		}
		fflush(stdout);

		// Show read/generated data
		printf("%s> Frame model: %d (%d interaction frames)\n",prog,frame_model,nintfra);
		printf("%s> Dimensions (d): %d\n",prog,dimensions);
		printf("%s> Distance Cutoff (maxr): %.2f\n",prog,cutoff);
		printf("%s> Nonbonding (nb): %d\n",prog,nonbonding);
		printf("%s> Nonbonding2 (bnb): %d\n",prog,nonbonding2);
		printf("%s> Bonding factor (bf): %.1f\n",prog,bonding_factor);
		printf("%s> Use bonding: %d\n",prog,use_bonding);
		printf("%s> Use J-I: %d\n",prog,use_ji);
		printf("%s> Number of Radial bins: %d\n",prog,nr);
		printf("%s> Rab bins [A]   =",prog);
		print_vector(br,nr+1,5,2);
		printf("\n");
		if(dimensions != 4) // Non Order_AVE
		{
			printf("%s> Number of cells per shell =",prog);
			print_vector(scell,nr,4);
			printf("\n");
			printf("%s> Number of cells in last shell: %d\n",prog,scell[nr-1]);
			printf("%s> Number of Chi bins for each shell =",prog);

			// Count the total number of cells in meshes and show Chi bins for each shell
			for(int i=0; i<nr; i++)
			{
				tcells += meshes[i]->ncells;
				tcells6D += meshes[i]->ncells * meshes[i]->ncells * (int)roundf(2*M_PI/meshes[i]->dchi); // it may be different for each shell...
				printf(" %d",(int)roundf(2*M_PI/meshes[i]->dchi)); // it may be different for each shell...
			}
			printf("\n%s>\n%s> Total number of 3D orientational cells (radial, thetaA, and phiA DoFs): %d\n",prog,prog,tcells);
			printf("%s> Total number of 6D cells (radial, thetaA, phiA, thetaB, phiB, and chi DoFs): %d\n",prog,tcells6D);

			if(gplot_switch)
			{
				sprintf(temp,"%s_mesh.gp",out_file);
				printf("%s>\n%s> Meshes written into: %s (Use \"gnuplot -persist %s\" command to visualize)\n",prog,prog,temp,temp);
				plotMeshes(meshes, nr, br, temp); // Plot all meshes in gnuplot
			}
		}
		else
		{
			tcells = nr * ncells[0] * ncells[0] * nchis;
			printf("\n%s>\n%s> Total number of 4D orientational cells (radial, alpha, beta, gamma DoFs): %d\n",prog,prog,tcells);
		}

		// Sequential Mapping (for bonding/non-bonding stuff)
		smapping[0] = 0; // Non-Bonding always go at "0" position
		fprintf(stdout,"%s> S-mapping: %d",prog,smapping[0]);
		int bi=1; // bonding index
		for(int i=1; i<10; i++)
		{
			if(i<=nonbonding)
				smapping[i] = -1; // Not-considered
			else
				if(i>nonbonding2 || !use_bonding)
					smapping[i] = 0; // Non-bonding
				else // Bonding
				{
					if(each_bonding)
					{
						smapping[i] = bi; // Bonding i+1, i+2, etc...
						bi++; // increase bonding index for "slice" mapping
					}
					else
						smapping[i] = 1; // Bonding (one map for all bonding)
				}
			fprintf(stdout," %d",smapping[i]);
		}
		fprintf(stdout,"\n");
		// This should change for considering i+1, i+2, etc... independent maps

		//
		// MAPs generation/reading stage (Knowledge-based meat)
		//

		// Write ICOSA-like maps (debugging)
		FILE *f_byaa;
		if(dimensions==3 && !disable_byAA) // 3D
		{
			sprintf(temp,"%s_byAA.txt",out_file);
			if( !(f_byaa = fopen(temp,"w") ) ) // Open output file
			{
				printf( "%s> Error, I can't create %s file! Forcing exit!\n", prog, temp );
				exit(1);
			}
		}

		int smap = 0; // Size of Map [bytes]
		long int tsmap=0; // Total Size of maps

		if(!map_switch) // Potential map not provided, then making maps protocol
		{
			int ir,ita,itb,ipa,ipb,ic; // Indices of current contact

			// Detailed Sippl's sigma stuff
			float current_sigma;
			current_sigma = (float) sippl_sigma;
			int **nij; // Number of contacts i-j map (regardless frame type)
			int ***nijr; // Number of contacts i-j-r map (regardless frame type)
			if(!constant_sigma || compute_stats) // if sigma is variable (depends on i-j)
			{
				nij = (int **) malloc(sizeof(int *)*nintfra);
				nijr = (int ***) malloc(sizeof(int **)*nintfra);
				for(int i=0; i<nintfra; i++)
				{
					nij[i] = (int *) malloc(sizeof(int)*nintfra); // allocation
					nijr[i] = (int **) malloc(sizeof(int *)*nintfra); // allocation
					for(int j=0; j<nintfra; j++)
					{
						nij[i][j] = 0; // initialization
						nijr[i][j] = (int *) malloc(sizeof(int)*nr); // allocation
						for(int r=0; r<nr; r++)
							nijr[i][j][r] = 0; // initialization
					}
				}
			}

			// Reading Weights Maps
			float **wmap;
			if(wmap_switch)
			{
				fprintf(stderr,"%s> Reading weights maps from: %s\n",prog,wmap_file);
				wmap = read_wmap(wmap_file,aa2i);
				dump_wmap(wmap,stderr);
			}

			fprintf(stderr,"%s> Pairwise contact maps for reference (All types together): %s\n",prog,temp);

			//
			// Memory Initializaton for Binned-maps "All"
			//

			// 3D-all-maps
			int *****xyallmap3D=NULL; // 2D xy-frame-type + Map of observations (technically 2D, but truly 3D = r(1D)+thetaA,psiA(2D)) (aminoacid type independent)
			xyallmap3D = (int *****) malloc( sizeof(int ****) * nslices);

			// 6D-all-maps
			int ****allmap=NULL; // Map of observations (technically 4D, but truly 6D = r(1D)+thetaA,psiA(2D)+thetaA,psiA(2D)+chi(1D)) (aminoacid type independent)
			int *******xyallmap=NULL;  // Non-bonding: 2D xy-frame-type + Map of observations (technically 4D, but truly 6D = r(1D)+thetaA,psiA(2D)+thetaA,psiA(2D)+chi(1D)) (aminoacid type independent)
			xyallmap = (int *******) malloc( sizeof(int ******) * nslices);

			if(!gmm_switch || gmm_resample || !gmm_logp) // Bin-maps stuff only if no GMMs or if GMM-Resampling or not GMM-LogP
			{
				smap = 0;
				if(dimensions==6 || dimensions==4)
				{
					for(int s=0; s<nslices; s++)
					{
						xyallmap[s] = NULL; // required for further memory allocation
						initMap6D(&xyallmap[s],nft);  // Non-bonding nft x nft allmap
						if(dimensions==4)
							for(int x=0; x<nft; x++)
								for(int y=0; y<nft; y++) // AP and PA
									smap += initMap(&xyallmap[s][x][y], nr, ncells[0], nchis);  // Non-bonding initialize 4D map for all contacts (reference, aa-independent)
						else
							for(int x=0; x<nft; x++)
								for(int y=0; y<nft; y++) // AP and PA
									smap += initMap(&xyallmap[s][x][y], meshes, nr);  // Non-bonding initialize 6D map for all contacts (reference, aa-independent)
					}
				}
				else
				{
					for(int s=0; s<nslices; s++)
					{
						xyallmap3D[s] = NULL; // required for further memory allocation
						initMap3D(&xyallmap3D[s],nft); // nft x nft allmap3D
						for(int x=0; x<nft; x++)
							for(int y=0; y<nft; y++) // AP and PA
								smap += initMap(&xyallmap3D[s][x][y], meshes, nr); // initialize all 3D map
					}
				}
				tsmap += smap;
			}

			fprintf(stderr,"%s> Filling 6D all-observations map... ",prog);
			long ninter = 0; // Number of interactions

			if(dimensions==3 || dimensions == 4)
				fprintf(stderr,"%8ld interactions to fill %8d cells!\n",ninter,tcells);
			else
				fprintf(stderr,"%8ld interactions to fill %8d cells!\n",ninter,tcells6D);

			fprintf(stderr,"%s> Pairwise contact maps by Frame type (%d or %d types)\n",prog,nintfra*nintfra/2 + nintfra/2, nintfra*nintfra);

			// 6D-xy-maps (or 4D)
			float ****allmapf=NULL;  // Non-bonding "All" map 6D
			int ******aamaps; // Non-bonding 8D Integer Maps for the 20x20 (400) asymmetric interactions (each aamaps[i][j] will contain a complete 6D map)
			int *********xyaamaps;  // Non-bonding 2D xy-frame-type + 8D Integer Maps for the 20x20 (400) asymmetric interactions (each aamaps[i][j] will contain a complete 6D map)
			xyaamaps = (int *********) malloc( sizeof(int *********) * nslices);

			// 3D-xy-maps
			float **allmap3Df=NULL; // "All" map 3D
			int ****aamaps3D; // 6D Integer Maps for the 20x20 (400) asymmetric interactions (each aamaps3D[i][j] will contain a complete 3D map)
			int *******xyaamaps3D; // 2D xy-frame-type + 6D Integer Maps for the 20x20 (400) asymmetric interactions (each aamaps3D[i][j] will contain a complete 3D map)
			xyaamaps3D = (int *******) malloc( sizeof(int *******) * nslices);

			//
			// GMM input data (observations)
			//
			field<mat> data; // Using Armadillo's "Fields" to store multi-dimensional "Mat"
			int ***ndata; // Matrix with the Number of data for each interaction frame and residue type (required for GMM dynamic memory allocation)
			if(gmm_switch)
			{
				fprintf(stderr,"Allocating %d-D GMM data...\n",dimensions);
				data.set_size(nft*nft, nintfra*nintfra, nslices); // Using Armadillo's "Fields" to store multi-dimensional "Mat"

				ndata = (int ***) malloc( sizeof(int **) * nslices);
				for(int s=0; s < nslices; s++)
				{
					ndata[s] = (int **) malloc( sizeof(int *) * nft*nft);
					for(int xy=0; xy < nft*nft; xy++)
					{
						ndata[s][xy] = (int *) malloc( sizeof( int ) * nintfra*nintfra);
						for(int ij=0; ij < nintfra*nintfra; ij++)
						{
							data(xy, ij, s) = mat(dimensions, 1, fill::zeros); // Allocating the first data element
							ndata[s][xy][ij] = 0; // Zero initialization of Number of data matrix for each interaction frame and residue type
						}
					}
				}
				fprintf(stderr,"Data for GMM learning was allocated!\n");
			}

			// Reading contacts
			smap = 0;
			if(disk_switch) // if contacts are read from disk on-the-fly
			{
				if(!gmm_switch || gmm_resample || !gmm_logp) // Bin-maps stuff only if no GMMs or if GMM-Resampling or not GMM-LogP
				{
					// Allocate and initialize 6D integer maps that contain the contacts (for both 3D and 6D)
					if(dimensions == 6 || dimensions == 4)
					{
						for(int s=0; s<nslices; s++)
						{
							xyaamaps[s] = NULL; // required for memory allocation
							initMap8D(&xyaamaps[s],nft);  // Non-bonding 2D xy-frame-type initialization

							for(int x=0; x<nft; x++)
								for(int y=0; y<nft; y++) // AP and PA
								{
									initMap6D(&xyaamaps[s][x][y],nintfra);

									if(dimensions==4)
										for(int i=0; i<nintfra; i++)
											for(int j=0; j<nintfra; j++) // non-redundant (i<=j for x!=y)
												smap += initMap(&xyaamaps[s][x][y][i][j], nr, ncells[0], nchis); // allocate/initialize i-j map
									else
										for(int i=0; i<nintfra; i++)
											for(int j=0; j<nintfra; j++) // non-redundant (i<=j for x!=y)
												smap += initMap(&xyaamaps[s][x][y][i][j], meshes, nr); // allocate/initialize i-j map
								}
						}
						tsmap += smap;
						printf("%s> Total size of the 210+1 non-redundant pairwise 6D-maps = %ld bytes (%.1f MB)\n",prog,tsmap,(float)tsmap/pow(2,20));
					}
					else // 3D
					{
						for(int s=0; s<nslices; s++)
						{
							xyaamaps3D[s] = NULL; // required for memory allocation
							initMap3D(&xyaamaps3D[s],nft); // 2D xy-frame-type initialization

						for(int x=0; x<nft; x++)
							for(int y=0; y<nft; y++) // AP and PA
							{
								initMap3D(&xyaamaps3D[s][x][y],nintfra); // 8D Map initialization: 20x20 (2D) + r(1D) + thetaA,psiA(2D)

								for(int i=0; i<nintfra; i++)
									for(int j=0; j<nintfra; j++)
										smap += initMap(&xyaamaps3D[s][x][y][i][j], meshes, nr); // allocate/initialize i-j map
							}
						}
						tsmap += smap;
						printf("%s> Total size of the 400+1 pairwise 3D-maps = %ld bytes (%.1f MB)\n",prog,tsmap,(float)tsmap/pow(2,20));
					}
				}

				fprintf(stdout,"%s> Filling all %dD maps from disk on-the-fly... for %d-dimensions\n",prog,dimensions,dimensions);

				timer.startTimer(); // timer
				ninter = 0; // Number of considered interactions
				int x,y; // Frame-type indices
				int i,j,s; // AA-type indices
				long xy,ij; // Current index
				contact mycontact; // Current contact
				uword nxyij = 0;
				long ncont = 0;

				// Read all contacts from file
				while( readContact(f_cont, &mycontact) > 0 ) // while contacts exist in file
				{


//							ncont, ninter, mycontact.d, mycontact.sd, mycontact.intra, ir, mycontact.thetaA, ita, mycontact.psiA, ipa, mycontact.thetaB, itb, mycontact.psiB, ipb, ic,

					// MON: check this "if"
					if( (mycontact.intra == use_intra || !mycontact.intra == use_inter ) && // Inter and/or intra-chain contacts
						(mycontact.sd > nonbonding || mycontact.sd == 0) && // Bonding and/or non-bonding
						 mycontact.d > br[0] && mycontact.d < br[nr] && // sometimes user may specify a smaller distance cutoff than available in contacts file
						( selected_sas == 0 || // No SAS filtration, all SAS will be considered
						  ( (sas_and &&
							( (selected_sas > 0 && mycontact.sasA > selected_sas && mycontact.sasB > selected_sas) || // if (+), both SAS must be higher than "selected_sas"
						      (selected_sas < 0 && mycontact.sasA < -selected_sas && mycontact.sasB < -selected_sas) ) ) ||
						   (!sas_and &&
						    ( (selected_sas > 0 && (mycontact.sasA > selected_sas || mycontact.sasB > selected_sas)) || // if (+), only one SAS must be higher than "selected_sas"
							  (selected_sas < 0 && (mycontact.sasA < -selected_sas || mycontact.sasB < -selected_sas)) ) )							  )
									 ) && // If (-), both SAS must be smaller than "-selected_sas"
						  (selected_sss[0] == '\0' || check_sss(&mycontact,selected_sss) ) // Residues must belong to selected SSs
					  )

					{
						if(keep_contacts < 1.0) // Reduced number of contacts enabled (keep_contacts is the ratio of contacts considered)
							if(rg->Random() >= keep_contacts ) // rg->Random() --> [0,1) Playing dice with Mersenne!
								continue; // skip current contact

						// Our old working stuff
						if(dimensions == 4)
							contact2bins_OA(&mycontact,br,ncells[0],nchis,&ir,&ita,&itb,&ic); // Return the 4D bin indices for each contact
						else
							contact2bins(&mycontact,meshes,br,&ir,&ita,&itb,&ipa,&ipb,&ic); // Return the 6D bin indices for each contact


//								ncont, ninter, mycontact.d,mycontact.sd,mycontact.intra, ir, mycontact.thetaA, ita, mycontact.psiA, ipa, mycontact.thetaB, itb, mycontact.psiB, ipb, ic,

						x = mycontact.froitA;
						y = mycontact.froitB;

						i = mapping[ iaa[mycontact.seqA] ] [1+4*mycontact.froitA]; // i-th interaction frame map
						j = mapping[ iaa[mycontact.seqB] ] [1+4*mycontact.froitB]; // j-th interaction frame map

						xy = x*nft + y; // current x-y index
						ij = i*nintfra + j; // current i-j index

						s = smapping[mycontact.sd]; // current sequential distance mapping
						if(s<0) // <0 sequential distance values are intended to discard contacts
							continue;


						if(!constant_sigma || compute_stats) // if sigma is variable (it depends on i-j)
						{
							nij[i][j] ++; // Counting the number of i-j contacts, regardless frame type
							nijr[i][j][ir] ++; // Counting the number of i-j-r contacts, regardless frame type
						}

						if(!gmm_switch || !gmm_logp) // Bin-maps stuff only if no GMMs or not GMM-LogP (not required for GMM-Resampling)
						{
							if(dimensions == 6) // 6D
								xyaamaps[s][x][y][i][j][ir][ meshes[ir]->icell[ita]+ipa ][ meshes[ir]->icell[itb]+ipb ][ic] ++; // Increase counter in 6D contact space
							else if(dimensions == 4) // 4D
								xyaamaps[s][x][y][i][j][ir][ita][itb][ic] ++; // Increase counter in 4D contact space
							else // 3D
							{
								xyaamaps3D[s][x][y][i][j][ir][ meshes[ir]->icell[ita]+ipa ] ++; // Increase counter in 3D contact space
								if(use_ji)
									xyaamaps3D[s+nsmaps][x][y][i][j][ir][ meshes[ir]->icell[itb]+ipb ] ++; // Increase counter in 3D contact space
							}
						}

						if(gmm_switch) // Loading data for GMM
						{
							nxyij = ndata[s][xy][ij]; // this should be faster...

							// Armadillo memory reallocation stuff
							if(data(xy,ij,s).n_cols == nxyij) // Memory reallocation (if necessary)
								data(xy,ij,s).resize(dimensions,nxyij+datablock);

							if(dimensions == 6) // 6D
							{
								data(xy,ij,s).col(nxyij)[0] = mycontact.d;
								data(xy,ij,s).col(nxyij)[1] = mycontact.thetaA;
								data(xy,ij,s).col(nxyij)[2] = mycontact.psiA;
								data(xy,ij,s).col(nxyij)[3] = mycontact.thetaB;
								data(xy,ij,s).col(nxyij)[4] = mycontact.psiB;
								data(xy,ij,s).col(nxyij)[5] = mycontact.chi;
								ndata[s][xy][ij]++;
							}
							else if(dimensions == 4) // 4D
							{
								data(xy,ij,s).col(nxyij)[0] = mycontact.d;
								data(xy,ij,s).col(nxyij)[1] = mycontact.thetaA;
								data(xy,ij,s).col(nxyij)[2] = mycontact.thetaB;
								data(xy,ij,s).col(nxyij)[3] = mycontact.chi;
								ndata[s][xy][ij]++;
							}
							else // 3D
							{
								// Data for Armadillo memory reallocation
								if(data(xy,ij,s).n_cols == nxyij) // Memory reallocation (if necessary)
								{
									data(xy,ij,s).resize(dimensions,nxyij+datablock);
									if(use_ji)
										data(xy,ij,s+nsmaps).resize(dimensions,nxyij+datablock);
								}
								data(xy,ij,s).col(nxyij)[0] = mycontact.d;
								data(xy,ij,s).col(nxyij)[1] = mycontact.thetaA;
								data(xy,ij,s).col(nxyij)[2] = mycontact.psiA;
								ndata[s][xy][ij]++;

								if(use_ji)
								{
									data(xy,ij,s+nsmaps).col(nxyij)[0] = mycontact.d;
									data(xy,ij,s+nsmaps).col(nxyij)[1] = mycontact.thetaB;
									data(xy,ij,s+nsmaps).col(nxyij)[2] = mycontact.psiB;
									ndata[s+nsmaps][xy][ij]++;
								}
							}
						}
						ninter++; // Counting considered interactions
					}

					// Update progress bar
					if(ncont % pbar == 0)
						indicator(stdout,"korp>",ncont,icont*keep_contacts,pblen);

					ncont++; // counting contacts present in file
				}
				indicator(stdout,"korp> ",icont,icont*keep_contacts,pblen);
				// All contacts screened!

				fprintf(stdout,"Total contacts in file (icont)= %ld  (ncont= %ld). %5.1f%% interactions considered (ninter)= %ld\n",icont,ncont,100*(float)ninter/icont,ninter);

//				// Debugging... shows the number of contacts per x/y and i/j pair

				timer.stopTimer();
				printf("Contacts reading time: %.3lf s\n",timer.getElapsedTime());

				// Using Armadillo's "Fields" to store multi-dimensional "Mat"
				field<mat> ref(nft*nft, nslices); // Refernece data (all IJ observables for a given XY pair of frames)
				gmm_diag gmmd_dummy,gmmd_best; //
				gmm_full gmmf_dummy,gmmf_best; //
				int ng; // Current number of gaussians

				// Gaussian Fest for XY and IJ interaction maps...
				float gscore = 0.0;
				float ****arma=NULL;  // Non-bonding "All" map 6D
				float ****dummymapf=NULL;  // Dummy map
				float **arma3D=NULL;  // Non-bonding "All" map 3D
				float **dummymapf3D=NULL;  // Dummy map 3D

				if(gmm_switch)
				{
					if(dimensions == 4) // 4D
					{
						initMap(&arma, nr, ncells[0], nchis); // allocate/initialize i-j map
						initMap(&dummymapf, nr, ncells[0], nchis); // allocate/initialize dummy 6D float map
					}
					else // 3D or 6D
					{
						initMap(&arma, meshes, nr); // allocate/initialize i-j map
						initMap(&dummymapf, meshes, nr); // allocate/initialize dummy 6D float map

						// MON: 3D and 6D should be separated...shouldn't they?
						initMap(&arma3D, meshes, nr); // allocate/initialize 3D i-j map
						initMap(&dummymapf3D, meshes, nr); // allocate/initialize dummy 3D float map
					}

					// Resizing all input data (observations) to avoid memory waste
					for(int s=0; s<nslices; s++)
						for(xy=0; xy < nft*nft; xy++)
							for(ij=0; ij < nintfra*nintfra; ij++)
								data(xy, ij, s).resize(dimensions,ndata[s][xy][ij]);

					if(fullgauss) // Full Gaussians
						fprintf(stdout,"%s> Gaussian fest! Full Gaussians GMM\n",prog);
					else // Diagonal Gaussians
						fprintf(stdout,"%s> Gaussian fest! Diagonal Gaussians GMM\n",prog);

					fprintf(stdout,"%s> %2s %2s %2s %2s %1s %3s %3s %10s %3s %8s %6s\n",prog,"x","y","i","j","s","aai","aaj","N","ng","GMMvsBin","t[s]");
					fprintf(stdout,"%s> ----------------------------------------------------\n",prog);
					for(int x=0; x<nft; x++)
						for(int y=0; y<nft; y++) // AP and PA
						{
							xy = x*nft + y;

							for(int i=0; i<nintfra; i++)
								for(int j=0; j<nintfra; j++) // non-redundant (i<=j for x!=y)
									for(int s=0; s<nslices; s++)
								{
									timer.startTimer(); // timer

									char iname[5],jname[5];
									resname_from_resnum(aas[i],iname);
									resname_from_resnum(aas[j],jname);

									ij = i*nintfra + j;


									if(data(xy,ij,s).n_cols == 0)
									{
										fprintf(stderr,"Sorry, empty data matrix for GMM learning... n_cols= %d  ndata= %d\n",data(xy,ij,s).n_cols,ndata[s][xy][ij]);
										fprintf(stderr,"%s> %2d %2d %2d %2d %1d %3s %3s %10d %3d %8.6f %6.2f\n",prog,x+1,y+1,i+1,j+1,s,iname,jname,data(xy,ij,s).n_cols,ng,gscore,timer.getElapsedTime());
										fprintf(stderr,"Probably, some residue does not have current interaction frame. Skipping!\n");
										continue;
										// MON: this prevents saving and optimizing unvalid GMMs according to current frames mapping...
									}

									if(gmm_logp) // Average Log(P) goodness-of-fit
									{
										if(fullgauss) // Full Gaussians
											gmmf(xy,ij,s) = optiGMMf(&ng, &gscore, data(xy,ij,s), ngauss, dngauss, nrepeats, nkm, nem, verb, gmm_tryall);
										else
											gmmd(xy,ij,s) = optiGMMd(&ng, &gscore, data(xy,ij,s), ngauss, dngauss, nrepeats, nkm, nem, verb, gmm_tryall);
									}
									else // Correlation-based goodness-of-fit (either observables or logP)
									{
										if(dimensions==3) // 3D
										{
											convertMap3D(xyaamaps3D[s][x][y][i][j], dummymapf3D, meshes, nr); // Compute Nobs(All)

											if(fullgauss) // Full Gaussians
												gmmf(xy,ij,s) = optiGMMf(&ng, &gscore, data(xy,ij,s), dummymapf3D, meshes, nr, br, ndata[s][xy][ij], ngauss, dngauss, nrepeats, nkm, nem, verb, gmm_tryall, gmm_obs, nre, resigma, arma3D);
											else // Diagonal Gaussians
												gmmd(xy,ij,s) = optiGMMd(&ng, &gscore, data(xy,ij,s), dummymapf3D, meshes, nr, br, ndata[s][xy][ij], ngauss, dngauss, nrepeats, nkm, nem, verb, gmm_tryall, gmm_obs, nre, resigma, arma3D);
										}
										else // 6D
										{
											// MON: DO THIS!
											convertMap(xyaamaps[s][x][y][i][j], dummymapf, meshes, nr); // Compute Nobs(All)

											if(fullgauss) // Full Gaussians
												gmmf(xy,ij,s) = optiGMMf(&ng, &gscore, data(xy,ij,s), dummymapf, meshes, nr, br, ndata[s][xy][ij], ngauss, dngauss, nrepeats, nkm, nem, verb, gmm_tryall, gmm_obs, nre, resigma, arma);
											else // Diagonal Gaussians
												gmmd(xy,ij,s) = optiGMMd(&ng, &gscore, data(xy,ij,s), dummymapf, meshes, nr, br, ndata[s][xy][ij], ngauss, dngauss, nrepeats, nkm, nem, verb, gmm_tryall, gmm_obs, nre, resigma, arma);
										}
									}

									if(ng==0) // If not valid GMM
									{
										fprintf(stderr,"Sorry, optiGMM did not obtain a valid GMM, forcing exit!\n");
										exit(1);
									}

									timer.stopTimer();

									// Showing gaussians
									if(verb>0)
									{
										fprintf(stdout,"\n#Gauss %8s  %10s %10s %10s %10s %10s %10s\n","Weight","r[A]","ThetaA","PsiA","ThetaB","PsiB","Chi");
										if(fullgauss) // Full Gaussians
											gmm_show6D(gmmf(xy,ij,s),stdout);// Show all Full Gaussians found in the GMM
										else // Diagonal Gaussians
											gmm_show6D(gmmd(xy,ij,s),stdout);// Show all Diagonal Gaussians found in the GMM
										gmmd(xy,ij,s).dcovs.print("Covariaces:");
									}

									// Saving i-j GMMS
//										// Saving GMMs

									if(gmm_resample)
									{
										if(fullgauss) // Full Gaussians
											gmm2obs(gmmf(xy,ij,s), arma3D, ndata[s][xy][ij], br, meshes, nr, nre, resigma);
										else // Diagonal Gaussians
											gmm2obs(gmmd(xy,ij,s), arma3D, ndata[s][xy][ij], br, meshes, nr, nre, resigma);
									}
									else
									{
										// Saving GMMs
										fprintf(stdout,"Dumping to disc xy-ij-s  xy= %d %d  ij= %d %d  s= %d  GMM\n",x,y,i,j,s);
										if(fullgauss) // Full Gaussians
											dumpGMMf(gmmf(xy, ij, s), f_map);
										else // Diagonal Gaussians
											dumpGMMd(gmmd(xy, ij, s), f_map);
									}

									fprintf(stdout,"%s> %2d %2d %2d %2d %1d %3s %3s %10d %3d %8.6f %6.2f\n",prog,x+1,y+1,i+1,j+1,s,iname,jname,data(xy,ij,s).n_cols,ng,gscore,timer.getElapsedTime());
									avg_ng[nintfra*nintfra*nslices*xy + nintfra*nintfra*s + ij] = ng; // storing number of gaussians for statistics

									// Joining all IJ data for a given XY into a reference data for such XY
									ref(xy,s) = join_rows( ref(xy,s), data(xy,ij,s) );
									data(xy, ij, s).reset();
								}
						}
				}

				// Reference map generation
				if(!gmm_switch || gmm_resample || !gmm_logp) // Bin-maps stuff only if no GMMs or if GMM-Resampling or not GMM-LogP
				{
					smap = 0;
					if(dimensions==3) //3D
					{
						fprintf(stdout,"%8ld contacts to fill %8d cells! %5.2f contacts/cell\n",ninter,tcells,(float)ninter/tcells);

						smap += initMap(&allmap3Df, meshes, nr);
						smap += initMap(&aamaps3Df, meshes, nr); // initialize 3D float map

						for(int s=0; s<nslices; s++)
							for(int x=0; x<nft; x++)
								for(int y=0; y<nft; y++) // AP and PA
									for(int i=0; i<nintfra; i++)
										for(int j=0; j<nintfra; j++) // non-redundant (i<=j for x!=y)
											accumulateMap3D(xyallmap3D[s][x][y], xyaamaps3D[s][x][y][i][j], meshes, nr);

						fprintf(stderr,"%s> Computing 3D all-observations float map (aminoacid type independent) from 3D all-observations integer map.\n",prog);
					}
					else // 6D
					{
						// Allocate and initialize 6D float maps
						if(dimensions == 4)
						{
							smap += initMap(&allmapf, nr, ncells[0], nchis); // allocate/initialize reference 6D float map
							smap += initMap(&aamapsf, nr, ncells[0], nchis); // initialize 6D float map
						}
						else
						{
							smap += initMap(&allmapf, meshes, nr); // allocate/initialize reference 6D float map
							smap += initMap(&aamapsf, meshes, nr); // initialize 6D float map
						}

						fprintf(stdout,"%8ld contacts to fill %8d cells! %5.2f contacts/cell\n",ninter,tcells6D,(float)ninter/tcells6D);

						for(int s=0; s<nslices; s++)
							for(int x=0; x<nft; x++)
								for(int y=0; y<nft; y++) // AP and PA
									for(int i=0; i<nintfra; i++)
										for(int j=0; j<nintfra; j++) // non-redundant (i<=j for x!=y)
											if(dimensions == 4) // 4D
												accumulateMap(xyallmap[s][x][y], xyaamaps[s][x][y][i][j], nr, ncells[0], nchis);
											else // 6D
												accumulateMap(xyallmap[s][x][y], xyaamaps[s][x][y][i][j], meshes, nr);

						fprintf(stderr,"%s> Converting %dD all-observations integer map (aminoacid type independent) into float %dD map.\n",prog,dimensions,dimensions);
					}
				}

				for(int s=0; s<nslices; s++) // bonding / non-bonding (i+1, i+2, ...)
				for(int x=0; x<nft; x++)  // frame x
					for(int y=0; y<nft; y++) // frame y (AP and PA)
					{
						int xy = x*nft + y;

						if(!gmm_switch || gmm_resample || !gmm_logp) // Bin-maps stuff only if no GMMs or if GMM-Resampling or not GMM-LogP
						{
							if(verb > 0)
								fprintf(stderr,"%s> Convert current XY Reference map into a float reference map.\n",prog);

							// Convert current XY Reference map into a float reference map
							if(dimensions==3) // 3D
							{

								aamaps3D = xyaamaps3D[s][x][y]; // loads the appropriate pointer into current "aamaps" (Observations)

								convertMap3D(xyallmap3D[s][x][y], allmap3Df, meshes, nr); // Compute Nobs(All)

								// MON: may be "allmap3Df" used instead "dummymapf3D" here ???
								if(gmm_switch && !gmm_obs) // required during Reference GMM generation
									convertMap3D(xyallmap3D[s][x][y], dummymapf3D, meshes, nr); // Compute Nobs(All)

								freeMap(xyallmap3D[s][x][y], meshes, nr); // All-N integer 3D map (allmap3D) not needed anymore
							}
							else // 6D
							{
								aamaps = xyaamaps[s][x][y]; // loads the appropriate pointer into current "aamaps" (Observations)

								if(dimensions==4) // 4D
								{
									convertMap(xyallmap[s][x][y],allmapf, nr, ncells[0], nchis); // Convert 6D Integer map into an already initialized Float map

									if(gmm_switch && !gmm_obs) // required during Reference GMM generation
										convertMap(xyallmap[s][x][y],dummymapf, nr, ncells[0], nchis); // Convert 6D Integer map into an already initialized Float map

									freeMap(xyallmap[s][x][y], nr, ncells[0], nchis); // All-N integer 6D map (allmap) not needed anymore
								}
								else // 6D
								{
									convertMap(xyallmap[s][x][y],allmapf, meshes, nr); // Convert 6D Integer map into an already initialized Float map

									if(gmm_switch && !gmm_obs) // required during Reference GMM generation
										convertMap(xyallmap[s][x][y],dummymapf, meshes, nr); // Convert 6D Integer map into an already initialized Float map

									freeMap(xyallmap[s][x][y], meshes, nr); // All-N integer 6D map (allmap) not needed anymore
								}
							}

							if(reference_stats > 0)
							{
								char xname[5], yname[5], kname[5];
								int ****allmaps[20]; // Map of observations (technically 4D, but truly 6D = r(1D)+thetaA,psiA(2D)+thetaA,psiA(2D)+chi(1D)) (aminoacid type independent)
								for(int j=0; j<nintfra; j++)
								{
									allmaps[j] = NULL;
									initMap(&allmaps[j], meshes, nr); // initialize all 6D map
									accumulateMap(allmaps[j], aamaps[i][j], meshes, nr); // Non-Bonding
								}

								// Average and Sigma computation
								if(reference_stats==1)
								{
									double avg, sig;
									fprintf(stderr,"Average and Sigma for each 20x reference map:\n");
									fprintf(stderr,"%3s: %8s +- %6s (%8s +- %6s)\n", "AA", "Average", "Sigma", "NormAvg", "NormSig");
									for(int k=0; k<nintfra; k++)
									{
										resname_from_resnum(aas[k],yname);
										avg = avgMap(allmaps[k], meshes, nr);
										sig = sigMap(allmaps[k], meshes, nr, avg);
										fprintf(stderr,"%3s: %8.3f +- %6.2f (%8.3f +- %6.3f)\n", yname, avg, sig, 1.0, sig/avg);
									}
									exit(0);
								}

								// Pearson's correlation of AA-wise references (20x)
								if(reference_stats==2)
								{
									// Header row
									resname_from_resnum(aas[y],yname);
									fprintf(stderr,"Pearson's correlation of AA-wise references (20x):\n");
									fprintf(stderr,"%4s ", "AA");
									for(int k=0; k<nintfra; k++)
									{
										resname_from_resnum(aas[k],kname);
										fprintf(stderr,"%4s ", kname);
									}
									fprintf(stderr,"\n");

									// Correlation matrices between 20x refrences
									for(int i=0; i<nintfra; i++)
									{
										resname_from_resnum(aas[i],kname);
										fprintf(stderr,"%4s ", kname);
										for(int j=0; j<nintfra; j++)
										{
											if(j<i)
												fprintf(stderr,"%4s ", "-");
											else
												fprintf(stderr,"%4.2f ", corrMaps(allmaps[i], allmaps[j],meshes, nr) );
										}
										fprintf(stderr,"\n");
									}
									fprintf(stderr,"\n");
									exit(0);
								}

								// Pearson's correlation of each X-Y pair vs. all the others:
								if(reference_stats==3)
								{
									for(int x=0; x<nintfra; x++)
									{
										resname_from_resnum(aas[x],xname);
										for(int y=0; y<nintfra; y++)
										{
											resname_from_resnum(aas[y],yname);
											fprintf(stderr,"Pearson's correlation of %s-%s vs all others:\n", xname, yname);
											fprintf(stderr,"%4s ", "AA");
											for(int k=0; k<nintfra; k++)
											{
												resname_from_resnum(aas[k],kname);
												fprintf(stderr,"%4s ", kname);
											}
											fprintf(stderr,"\n");

											for(int i=0; i<nintfra; i++)
											{
												resname_from_resnum(aas[i],kname);
												fprintf(stderr,"%4s ", kname);
												for(int j=0; j<nintfra; j++)
													fprintf(stderr,"%4.2f ", corrMaps(aamaps[x][y], aamaps[i][j],meshes, nr) );
												fprintf(stderr,"\n");
											}
											fprintf(stderr,"\n");
										}
									}
									exit(0);
								}
							}
						}

						// GMM reference computation
						if(gmm_switch)
						{
							fprintf(stderr,"%s> GMM reference computation.\n",prog);

							if(gmm_logp)
							{
								if(fullgauss) // Full Gaussians
									refgmmf(xy,s) = optiGMMf(&ng, &gscore, ref(xy,s), ngauss, dngauss, nrepeats, nkm, nem, verb, gmm_tryall);
								else
									refgmmd(xy,s) = optiGMMd(&ng, &gscore, ref(xy,s), ngauss, dngauss, nrepeats, nkm, nem, verb, gmm_tryall);
							}
							else // Correlation-based goodness-of-fit (either observations or logP)
							{
								if(dimensions==3) // 3D
								{
									if(fullgauss) // Full Gaussians
										refgmmf(xy,s) = optiGMMf(&ng, &gscore, ref(xy,s), allmap3Df, meshes, nr, br, ref(xy,s).n_cols, ngauss, dngauss, nrepeats, nkm, nem, verb, gmm_tryall, gmm_obs, nre, resigma, arma3D);
									else // Diagonal Gaussians
										refgmmd(xy,s) = optiGMMd(&ng, &gscore, ref(xy,s), allmap3Df, meshes, nr, br, ref(xy,s).n_cols, ngauss, dngauss, nrepeats, nkm, nem, verb, gmm_tryall, gmm_obs, nre, resigma, arma3D);
								}
								else // 6D
								{
									// MON: DO THIS !!!
									if(fullgauss) // Full Gaussians
										refgmmf(xy,s) = optiGMMf(&ng, &gscore, ref(xy,s), allmapf, meshes, nr, br, ref(xy,s).n_cols, ngauss, dngauss, nrepeats, nkm, nem, verb, gmm_tryall, gmm_obs, nre, resigma, arma);
									else // Diagonal Gaussians
										refgmmd(xy,s) = optiGMMd(&ng, &gscore, ref(xy,s), allmapf, meshes, nr, br, ref(xy,s).n_cols, ngauss, dngauss, nrepeats, nkm, nem, verb, gmm_tryall, gmm_obs, nre, resigma, arma);
								}
							}

							if(ng==0) // If not valid GMM
							{
								fprintf(stderr,"Sorry, optiGMM did not obtain a valid GMM, forcing exit!\n");
								exit(1);
							}

							fprintf(stdout,"%s> %2d %2d %2d %2d %1d %3s %3s %10d %3d %8.6f %6.2f\n",prog,x+1,y+1,0,0,s,"ALL","ALL",ref(xy,s).n_cols,ng,gscore,timer.getElapsedTime());

							avg_ng[nintfra*nintfra*nslices*nft*nft + nslices*xy + s] = ng; // storing number of gaussians for statistics

							// MON: check "resampling"
							// Overwriting the bin-wise reference map "allmapf"
							if(gmm_resample)
							{
								fprintf(stdout,"%s> Resampling GMM into our Map...\n",prog);
								// Resample a GMM into our Map structure
								if(dimensions==3) // 3D
								{
									if(gmm_obs)
									{
										// Resample a GMM into an Observables float map using our Map structure
										if(fullgauss) // Full Gaussians
											gmm2obs(refgmmf(xy,s), allmap3Df, ref(xy,s).n_cols, br, meshes, nr, nre, resigma);
										else // Diagonal Gaussians
											gmm2obs(refgmmd(xy,s), allmap3Df, ref(xy,s).n_cols, br, meshes, nr, nre, resigma);
									}
									else
									{
										// Compute the Log(P) map from a Diagonal GMM (using our Map structure)
										if(fullgauss) // Full Gaussians
											gmm2logP(refgmmf(xy,s), allmap3Df, br, meshes, nr);
										else // Diagonal Gaussians
											gmm2logP(refgmmd(xy,s), allmap3Df, br, meshes, nr);
									}
								}
								else // 6D
								{
									if(gmm_obs)
									{
										// Resample a GMM into an Observables float map using our Map structure
										if(fullgauss) // Full Gaussians
											gmm2obs(refgmmf(xy,s), allmapf, ref(xy,s).n_cols, br, meshes, nr, nre, resigma);
										else // Diagonal Gaussians
											gmm2obs(refgmmd(xy,s), allmapf, ref(xy,s).n_cols, br, meshes, nr, nre, resigma);
									}
									else
									{
										// Compute the Log(P) map from a Diagonal GMM (using our Map structure)
										if(fullgauss) // Full Gaussians
											gmm2logP(refgmmf(xy,s), allmapf, br, meshes, nr);
										else // Diagonal Gaussians
											gmm2logP(refgmmd(xy,s), allmapf, br, meshes, nr);
									}
								}
							}
							else // Pure GMM
							{
								// Saving i-j GMMS
								fprintf(stdout,"Dumping reference GMM xy %2d s %1d to disk ...\n",xy,s);
								if(fullgauss) // Full Gaussians
									dumpGMMf(refgmmf(xy,s), f_map);
								else // Diagonal Gaussians
									dumpGMMd(refgmmd(xy,s), f_map);
							}
						}

						// Bin-maps stuff only if no GMMs or if GMM-Resampling
						float weight;
						if(!gmm_switch || gmm_resample)
						{
							for(int i=0; i<nintfra; i++)
							{
								// Skip missing intereacting frames, e.g. GLY does not have CB...
								if(x >= mapping[i][0]) // number of interacting frames for i-th residue
									continue;

								weight = 1.0;

								if(other_reference)
								{
									// Mon: The new philosophy for Reference maps should be here!
									initMap(&allmap, meshes, nr); // initialize all 6D map

									for(int j=0; j<nintfra; j++)
										accumulateMap(allmap, aamaps[i][j], meshes, nr); // Non-Bonding

									convertMap(allmap,allmapf, meshes, nr); // Convert 6D Integer map into an already initialized Float map
								}

								for(int j=0; j<nintfra; j++)
								{
									// Skip missing intereacting frames, e.g. GLY does not have CB...
									if(y >= mapping[j][0]) // number of interacting frames for j-th residue
										continue;

									int ij = i*nintfra + j;

									if(!constant_sigma || compute_stats) // if sigma is variable (it depends on i-j)
										current_sigma = sippl_sigma * (float)nij[i][j]/tcells6D; // i-j dependent sigma

									if(wxy_switch)
									{
										weight = 1.0;
										if( (i==aa2i[wx] && j==aa2i[wy]) || (i==aa2i[wy] && j==aa2i[wx]) ) // i-j and j-i the same
											weight = wxy;
									}

									if(wmap_switch)
										weight = wmap[i][j];

									if(dimensions==3) // 3D
									{
										char iname[5],jname[5];
										resname_from_resnum(aas[i],iname);
										resname_from_resnum(aas[j],jname);
										printf("%s-%s ",iname,jname);

										if(gmm_resample) // Overwriting the bin-wise reference map "allmap3Df" with re-sampled versions
										{
											if(gmm_obs)
											{
												// Resample a GMM into an Observables float map using our Map structure
												if(fullgauss) // Full Gaussians
													gmm2obs(gmmf(xy, ij, s), aamaps3Df, ndata[s][xy][ij], br, meshes, nr, nre, resigma);
												else // Diagonal Gaussians
													gmm2obs(gmmd(xy, ij, s), aamaps3Df, ndata[s][xy][ij], br, meshes, nr, nre, resigma);
											}
											else
											{
												// Compute the Log(P) map from a Diagonal GMM (using our Map structure)
												if(fullgauss) // Full Gaussians
													gmm2logP(gmmf(xy, ij, s), aamaps3Df, br, meshes, nr);
												else // Diagonal Gaussians
													gmm2logP(gmmd(xy, ij, s), aamaps3Df, br, meshes, nr);
											}
										}
										else
											convertMap3D(aamaps3D[i][j], aamaps3Df, meshes, nr); // Convert 3D Integer map into an already initialized Float map

										freeMap(aamaps3D[i][j], meshes, nr); // All-N integer 6D map (aamaps[i][j]) not needed anymore
										free(aamaps3D[i][j]);

										if(tau_switch) // Only available for 3D
										{
											sprintf(temp,"%s_tau_r%c%c.txt",out_file,aas[i],aas[j]);
											writeTau(temp,aamaps3Df,meshes,br,nr);
										}
									}
									else // 6D
									{
										char iname[5],jname[5];
										resname_from_resnum(aas[i],iname);
										resname_from_resnum(aas[j],jname);

										if(gmm_resample) // Overwriting the bin-wise reference map "allmapf"
										{
											if(gmm_obs)
											{
												// Resample a GMM into an Observables float map using our Map structure
												if(fullgauss) // Full Gaussians
													gmm2obs(gmmf(xy, ij, s), aamapsf, ndata[s][xy][ij], br, meshes, nr, nre, resigma);
												else // Diagonal Gaussians
													gmm2obs(gmmd(xy, ij, s), aamapsf, ndata[s][xy][ij], br, meshes, nr, nre, resigma);
											}
											else
											{
												// Compute the Log(P) map from a Diagonal GMM (using our Map structure)
												if(fullgauss) // Full Gaussians
													gmm2logP(gmmf(xy, ij, s), aamapsf, br, meshes, nr);
												else // Diagonal Gaussians
													gmm2logP(gmmd(xy, ij, s), aamapsf, br, meshes, nr);

												fprintf(stderr,"Sorry, GMM without resampling in 6D not implemented yet! Forcing exit!\n");
												exit(1);
											}
										}
										else
										{
											if(dimensions == 4) // 4D
											{
												convertMap(aamaps[i][j],aamapsf, nr, ncells[0], nchis); // Convert 6D Integer map into an already initialized Float map
												freeMap(aamaps[i][j], nr, ncells[0], nchis); // All-N integer 6D map (aamaps[i][j]) not needed anymore
											}
											else // 6D
											{
												convertMap(aamaps[i][j],aamapsf, meshes, nr); // Convert 6D Integer map into an already initialized Float map
												freeMap(aamaps[i][j], meshes, nr); // All-N integer 6D map (aamaps[i][j]) not needed anymore
											}
										}

										free(aamaps[i][j]);
									}

									// GENERATING THE POTENTIAL MAP
									switch(reftype)
									{
									case 1: // ORDER_AVE reference state
										if(dimensions==3) // 3D
										{
											if(verb>0)
												printf("%s> ORDER_AVE's reference state (3D RAPDF i-j and j-i) ",prog);

											if(gmm_resample && !gmm_obs) // Mon: Consider name change: gmm_resample --> gmm_obs or gmm_logp
												subtractMap(aamaps3Df, allmap3Df, meshes, nr);
											else
												createMapOrderAVE(aamaps3Df, allmap3Df, meshes, nr, normbydist, izero, tzero, current_sigma, weight);
										}
										else // 4D or 6D
										{
											if(verb>0)
												printf("%s> ORDER_AVE's reference state (%dD RAPDF only i-j) sippl=%4.1f %c%c_wxy= %.2f ", prog, dimensions, current_sigma, wx, wy, weight);

											if(dimensions == 4) // 4D
											{
												if(gmm_resample && !gmm_obs)
													subtractMap(aamapsf, allmapf, nr, ncells[0], nchis);
												else
													createMapOrderAVE(aamapsf, allmapf, nr, ncells[0], nchis, normbydist, izero, tzero, current_sigma, weight);
											}
											else // 6D
											{
												if(gmm_resample && !gmm_obs)
													subtractMap(aamapsf, allmapf, meshes, nr);
												else
													createMapOrderAVE(aamapsf, allmapf, meshes, nr, normbydist, normref, izero, tzero, current_sigma, weight);
											}
										}
										break;
									case 2:
										if(dimensions==3)
										{
											if(verb>0)
												printf("%s> Quasi-chemical reference state (3D KBP i-j and j-i) ",prog);
											createMapKBP(aamaps3Df, allmap3Df, meshes, nr, xi[i]*xi[j]);
										}
										else
										{
											if(verb>0)
												printf("%s> Quasi-chemical reference state (6D KBP i-j only) ",prog);
											createMapKBP(aamapsf, allmapf, meshes, nr, xi[j]*xi[i], izero, tzero);
										}
										break;
									case 3:
										if(dimensions==3)
										{
											if(verb>0)
												printf("%s> Finite ideal-gas reference state (3D DFIRE's i-j and j-i) ",prog);
											createMapDFIRE(aamaps3Df, allmap3Df, meshes, nr, br);
										}
										break;
									case 4:
										if(dimensions==3)
										{
											if(verb>0)
												printf("%s> Finite ideal-gas reference state (3D ICOSA-like i-j and j-i) ",prog);
											createMapMyICOSA(aamaps3Df, allmap3Df, meshes, nr, br);
										}
										break;
									default:
										printf("%s> Please, select a valid reference state! You've selected: %d. Forcing exit!\n",prog,reftype);
										exit(1);
										break;
									}
									if(verb>0)
										printf("(%d bytes, %f MB)\n",smap,smap/pow(2,20));

									// DUMPING POTENTIAL MAP INTO FILE
									if(!gmm_switch || gmm_resample)
									{
										if(verb>0)
											fprintf(stdout,"%s> Dump %dD map x=%1d y=%1d i=%2d j=%2d %d into file.\n",prog,dimensions,x,y,i,j,s);
										if(dimensions==3) // 3D
										{
											dumpMapICOSA(aamaps3Df, meshes, nr, f_map);
											if(!disable_byAA)
											{
												fprintf(f_byaa,"%s> Dump map %2d %2d %1d into file.\n",prog,i,j,s);
												printMap(f_byaa, aamaps3Df, meshes, nr, nchis, mynorm);
											}
										}
										else if(dimensions == 4) // 4D
											dumpMap(aamapsf, nr, ncells[0], nchis, f_map);
										else // 6D
											dumpMap(aamapsf, meshes, nr, f_map);
									}
								}
							}
						}
					}

				fprintf(stderr,"All maps stuff seems complete!...\n");

				if(gmm_switch)
				{
					// MON: check this
					if(dimensions==3) // 3D
					{
						freeMap(arma3D, meshes, nr); // Not needed anymore
						freeMap(dummymapf3D, meshes, nr);
					}
					else if(dimensions == 4) // 4D
					{
						freeMap(arma, nr, ncells[0], nchis);
						freeMap(dummymapf, nr, ncells[0], nchis);
					}
					else // 6D
					{
						freeMap(arma, meshes, nr); // Not needed anymore
						freeMap(dummymapf, meshes, nr);
					}

					// Some statistics about the selected number of gaussians per GMM
					float favg_ng = average(avg_ng,nintfra*nintfra*nft*nft*nslices);
					printf("\n%s> Number of ij gaussians per GMM: %.2f +- %.2f\n",prog,favg_ng,sigma(avg_ng,nintfra*nintfra*nft*nft*nslices,favg_ng));
					favg_ng = average(avg_ng+nintfra*nintfra*nft*nft*nslices,nft*nft*nslices);
					printf("%s> Number of reference gaussians per GMM: %.2f +- %.2f\n",prog,favg_ng,sigma(avg_ng+nintfra*nintfra*nft*nft*nslices,nft*nft*nslices,favg_ng));
				}

				// MON: this must be within the last for-loop... otherwise memory waste...
				if(!gmm_switch || gmm_resample || !gmm_logp) // Bin-maps stuff only if no GMMs or if GMM-Resampling or not GMM-LogP
				{
					// Free memory
					if(dimensions==3) // 3D
					{
						// Free the 2D part of the 3D integer maps
						for(int x=0; x<nintfra; x++)
							free(aamaps3D[x]);
						free(aamaps3D);

						// Free "allmap3Df"
						freeMap(allmap3Df, meshes, nr);
						free(allmap3Df);

						// Free the 2D part of the 8D float maps
						for(int s=0; s<nslices; s++)
						{
							for(int x=0; x<nft; x++)
								free(xyaamaps3D[s][x]);
							free(xyaamaps3D[s]);
						}
						free(xyaamaps3D);

					}
					else if(dimensions == 4) // 4D
					{
						// Free the 2D part of the 6D integer maps
						for(int x=0; x<nintfra; x++)
							free(aamaps[x]);
						free(aamaps);

						// Free "allmapf"
						freeMap(allmapf, nr, ncells[0], nchis);

						// Free 6D map for X-Y pair
						freeMap(aamapsf, nr, ncells[0], nchis);

						// Free the 2D part of the 8D float maps
						for(int s=0; s<nslices; s++)
						{
							for(int x=0; x<nft; x++)
								free(xyaamaps[s][x]);
							free(xyaamaps[s]);
						}
						free(xyaamaps);
					}
					else // 6D
					{
						// Free the 2D part of the 6D integer maps
						for(int x=0; x<nintfra; x++)
							free(aamaps[x]);
						free(aamaps);

						// Free "allmapf"
						freeMap(allmapf, meshes, nr);

						// Free 6D map for X-Y pair
						freeMap(aamapsf, meshes, nr);

						// Free the 2D part of the 8D float maps
						for(int s=0; s<nslices; s++) // Mon: check this!
						{
							for(int x=0; x<nft; x++)
								free(xyaamaps[s][x]);
							free(xyaamaps[s]);
						}
						free(xyaamaps);
					}
				}
			}

			printf("\n%s> Total size of the maps = %ld bytes (%.2f MB)\n%s> END!\n",prog,tsmap,(float)tsmap/pow(2,20),prog);
			// STATISTICS
			if(!constant_sigma || compute_stats) // if sigma is variable (it depends on i-j)
			{
				// Number of i-j contacts map
				printf("Number of i-j contacts map:\n");
				char iname[5];
				// Header row
				printf("#AA");
				for(int i=0; i<nintfra; i++)
				{
					resname_from_resnum(aas[i],iname);
					printf(" %7s",iname);
				}
				printf("\n");
				// Remaining rows
				for(int i=0; i<nintfra; i++)
				{
					resname_from_resnum(aas[i],iname);
					printf("%3s",iname);
					print_vector(nij[i],nintfra,7);
					printf("\n");
				}

				// Number of i-j contacts map
				int nt = 0; // total contacts
				printf("\nAverage number of contacts per cell and i-j:\n");
				// Header row
				printf("#AA");
				for(int i=0; i<nintfra; i++)
				{
					resname_from_resnum(aas[i],iname);
					printf(" %7s",iname);
				}
				printf("\n");
				// Remaining rows
				for(int i=0; i<nintfra; i++)
				{
					resname_from_resnum(aas[i],iname);
					printf("%3s",iname);
					for(int j=0; j<nintfra; j++)
					{
						nt += nij[i][j];
						printf(" %7.3f", (float)nij[i][j]/tcells6D);
					}
					printf("\n");
				}

				// Global radial profile
				float vt,vi;
				vt = 4 * M_PI * (powf(br[nr],3) - powf(br[0],3)) / 3;
				printf("\nGlobal radial profile (vt= %f nr= %d br= %f nt= %d):\n", vt, nr,br[nr],nt);
				printf("ALL-ALL: ");
				for(int r=0; r<nr; r++)
				{
					int ri = 0; // contacts per i-j
					for(int i=0; i<nintfra; i++)
						for(int j=0; j<nintfra; j++)
							ri += nijr[i][j][r]; // add all contacts for current i-j

					// Normalization: (ri/nt) / (vi/vt)
					vi = 4*M_PI*(powf(br[r+1],3) - powf(br[r],3)) / 3;
					printf(" %3.0f", 100*((float)ri/vi) / ((float)nt/vt));
				}
				printf("\n\n");

				printf("\ni-j radial profile:\n#      ");
				print_vector(br,nr+1,4);
				printf("\n");
				for(int i=0; i<nintfra; i++)
					for(int j=0; j<nintfra; j++)
					{
						resname_from_resnum(aas[i],iname);
						printf("%3s",iname);
						resname_from_resnum(aas[j],iname);
						printf("-%3s: ",iname);

						for(int r=0; r<nr; r++)
						{
							// Normalization: ri/nt

							// Normalization: (ri/nt) / (vi/vt)
							vi = 4*M_PI*(powf(br[r+1],3) - powf(br[r],3)) / 3;
							printf(" %4.0f", 100*((float)nijr[i][j][r]/vi) / ((float)nij[i][j]/vt));
						}
						printf("\n");
					}
				printf("\n\n");

				printf("\ni-j/j-i asymmetry radial profile:\n#      ");
				print_vector(br,nr+1,4);
				printf("\n");
				for(int i=0; i<nintfra; i++)
					for(int j=0; j<nintfra; j++)
					{
						resname_from_resnum(aas[i],iname);
						printf("%3s",iname);
						resname_from_resnum(aas[j],iname);
						printf("-%3s: ",iname);

						for(int r=0; r<nr; r++)
						{
							// Normalization: ri/nt

							// Normalization: (ri/nt) / (vi/vt)
							vi = 4*M_PI*(powf(br[r+1],3) - powf(br[r],3)) / 3;
							printf(" %4.1f", (((float)nijr[i][j][r]/(float)nij[i][j])) / ((float)nijr[j][i][r]/(float)nij[j][i]));
						}
						printf("\n");
					}
				printf("\n\n");
			}

			sprintf(temp,"%s_map.bin",out_file);
			printf("%s>\n%s> Potential map file generated: %s\n%s>\n",prog,prog,temp,prog);
			fclose(f_map);
			exit(0);
		}
		else // Reading potential maps from file (either Bin-wise or GMM)
		{
			if(gmm_switch) // GMM
			{
				printf("%s> Reading GMM maps (3D, 4D, or 6D):\n",prog);

				// First reading all x-y and i-j maps
				for(int x=0; x<nft; x++)
					for(int y=0; y<nft; y++) // AP and PA
					{
						int xy = nft*x + y;

						// Read i-j GMMs
						for(int i=0; i<nintfra; i++)
						{
							// Skip missing intereacting frames
							if(x >= mapping[i][0]) // number of interacting frames for i-th residue
								continue;

							for(int j=0; j<nintfra; j++)
							{
								// Skip missing intereacting frames
								if(y >= mapping[j][0]) // number of interacting frames for j-th residue
									continue;

								for(int s=0; s<nslices; s++)
								{
									int ij = nintfra*i + j;

									fprintf(stdout,"x= %d  y= %d  i= %2d  j= %2d  s= %1d GMM:\n",x,y,i+1,j+1,s);

									if(fullgauss) // Full Gaussians
									{
										gmmf(xy, ij, s) = readGMMf(f_map);
										if(verb>0)
										{
											gmmf(xy, ij, s).hefts.print("weights:");
											gmmf(xy, ij, s).means.print("means:");
											gmmf(xy, ij, s).fcovs.print("fcovs:");
										}
									}
									else // Diagonal Gaussians
									{
										gmmd(xy, ij, s) = readGMMd(f_map);
										if(verb>0)
										{
											gmmd(xy, ij, s).hefts.print("weights:");
											gmmd(xy, ij, s).means.print("means:");
											gmmd(xy, ij, s).dcovs.print("dcovs:");
										}
									}
								}
							}
						}
					}

				// Second reading all x-y reference maps
				for(int s=0; s<nslices; s++)
					for(int x=0; x<nft; x++)
						for(int y=0; y<nft; y++) // AP and PA
						{
							int xy = nft*x + y;

							// Read Reference GMMs
							fprintf(stdout,"Reading reference GMM: x= %d  y= %d  i= %2d  j= %2d  s= %1d\n",x,y,0,0,s);

							if(fullgauss) // Full Gaussians
							{
								refgmmf(xy, s) = readGMMf(f_map);
								if(verb>0)
								{
									refgmmf(xy, s).hefts.print("weights:");
									refgmmf(xy, s).means.print("means:");
									refgmmf(xy, s).fcovs.print("fcovs:");
								}
							}
							else // Diagonal Gaussians
							{
								refgmmd(xy, s) = readGMMd(f_map);
								if(verb>0)
								{
									refgmmd(xy, s).hefts.print("weights:");
									refgmmd(xy, s).means.print("means:");
									refgmmd(xy, s).dcovs.print("dcovs:");
								}
							}
						}

				printf("%s> GMM %dD maps read!\n",prog,dimensions);

				if(gmm_resample)
				{
					fprintf(stderr,"Sorry, energy evaluation from resampled GMM not available yet! Forcing exit!\n");
					exit(0);
				}
			}
			else // Bin-wise
			{
				for(int s=0; s<nslices; s++)
				{
					if(dimensions==3) // 3D
					{
						maps3D[s] = NULL; // required for automatic memory allocation
						initMap3D(&maps3D[s],nft); // allocate and initialize the first 2D (xy)

						smap=0;
						printf("%s> Reading Bin-wise 3D maps:\n",prog);
						for(int x=0; x<nft; x++)
							for(int y=0; y<nft; y++) // AP and PA
							{
								initMap3D(&maps3D[s][x][y],nintfra); // allocate and initialize the first 2D (ij)

								for(int i=0; i<nintfra; i++)
								{
									// Skip missing intereacting frames, e.g. GLY does not have CB...
									if(x >= mapping[i][0]) // number of interacting frames for i-th residue
										continue;

									for(int j=0; j<nintfra; j++)
									{
										// Skip missing intereacting frames, e.g. GLY does not have CB...
										if(y >= mapping[j][0]) // number of interacting frames for j-th residue
											continue;

										printf("%s> Reading Bin-wise 3D map: %1d %2d %2d %2d %2d\n",prog,s,x,y,i,j);

										maps3D[s][x][y][i][j] = getMapICOSA(f_map, meshes, nr, &smap); // Get raw Map from binary FILE (automatic memory allocation)

										if(!disable_byAA)
										{
											char iname[5],jname[5];
											resname_from_resnum(aas[i],iname);
											resname_from_resnum(aas[j],jname);
											fprintf(f_byaa,"%s> 3D-map %d-%d (x-y) %s-%s (i-j) s=%d\n",prog,x,y,iname,jname,s);
											printMap(f_byaa, maps3D[s][x][y][i][j], meshes, nr, nchis, mynorm);
										}
									}
								}
							}
						printf("%s> All 3D-maps read! (%d bytes, %f MB)\n",prog,smap,smap/pow(2,20));
					}
					else // 4D or 6D
					{
						maps6D[s] = NULL;
						initMap8D(&maps6D[s],nft); // allocate and initialize the first 2D (xy)

						printf("%s> Reading Bin-wise %dD maps:\n",prog,dimensions);
						smap=0;
						for(int x=0; x<nft; x++)
							for(int y=0; y<nft; y++) // AP and PA
							{
								initMap6D(&maps6D[s][x][y],nintfra); // allocate and initialize the first 2D (ij)

								char iname[5],jname[5];

								for(int i=0; i<nintfra; i++)
								{
									// Skip missing intereacting frames, e.g. GLY does not have CB...
									if(x >= mapping[i][0]) // number of interacting frames for i-th residue
										continue;

									resname_from_resnum(aas[i],iname);

									for(int j=0; j<nintfra; j++)
									{
										// Skip missing intereacting frames, e.g. GLY does not have CB...
										if(y >= mapping[j][0]) // number of interacting frames for j-th residue
											continue;

										resname_from_resnum(aas[j],jname);
										printf("%s> Reading Bin-wise %dD map (%s-%s): %1d %2d %2d %2d %2d\n",prog,dimensions,iname,jname,s,x,y,i,j);

										if(dimensions == 4) // 4D
										{
											maps6D[s][x][y][i][j] = getMap(f_map, nr, ncells[0], nchis, &smap); // Get raw 6D Map from binary FILE (automatic memory allocation)
											// MON: Print Order_AVE 4D raw Map (REMOVE ME!)
											if(verb > 0)
												printMap(stdout, maps6D[s][x][y][i][j], nr, ncells[0], nchis);
										}
										else // 6D
											maps6D[s][x][y][i][j] = getMap(f_map, meshes, nr, &smap); // Get raw 6D Map from binary FILE (automatic memory allocation)
									}
								}
							}
						printf("%s> All %dD-maps read! (%d bytes, %f MB)\n",prog,dimensions,smap,smap/pow(2,20));
					}
				}
			}
		}

		if(dimensions==3 && !disable_byAA)
			fclose(f_byaa);
	}
	printf("%s> Map reading stuff finished!\n",prog);

	// Compute Energy for given PDBs
	if(map_switch || colbypass>0) // (only if Map was provided)
	{
		float *energies; // Raw energies for every PDB
		energies = (float *) malloc( sizeof(float) * npdbs );

		// Open for writing energy file
		FILE *f_ener; // Binary contacts file

		if(!noenergy_switch)
		{
			if(colbypass > 0)
				sprintf(temp,"%s_bypass.txt",out_file);
			else
				sprintf(temp,"%s_korp.txt",out_file);

			if( !(f_ener = fopen(temp,"w") ) )
			{
				printf( "%s> Error, I can't write into %s text file! Forcing exit!\n", prog, temp );
				exit(1);
			}
			if(colbypass > 0)
				fprintf(f_ener,"#%-20s %.12s\n","PDB-ID","Bypass_energy");
			else
				fprintf(f_ener,"#%-20s %.12s\n","PDB-ID","KORP_energy");
		}

		Macromolecule *pdb;

		// OpenMP es una maravilla!!! "one-liner 5x speed increase on 8 cores (2011)"
		#pragma omp parallel for
		for(int ipdb=0; ipdb<npdbs; ipdb++)
		{
			if(colbypass > 0)
			{
				printf("%s> %5d) By-passing energy computation for PDB %s\n",prog,ipdb+1,pdbids[ipdb]);
				energies[ipdb] = pdbbypass[ipdb];
				if(!noenergy_switch)
					fprintf(f_ener,"%20.20s %12.6f\n",pdbids[ipdb],energies[ipdb]);
			}
			else
			{
				float energy = 0.0; // energy
				long icont = 0; // Index of contacts for current PDB
				contact *contacts=NULL;
				printf("%s> %5d) Processing PDB %s\n",prog,ipdb+1,pdbids[ipdb]);

				// Read pdb
				pdb = new Macromolecule( pdbids[ipdb] );
				pdb->readPDB( pdbids[ipdb] );

				if(verb>0)
					pdb->info(stdout);
				fprintf(stderr,"%s> Read %d atoms and %d residues from %s\n",prog,pdb->get_num_atoms(),pdb->get_num_fragments(),pdbids[ipdb]);

				// Required when some PDB files contain bad atom order... (MON: This may slow down a 10%, add a disable option later)
				if(pdb->format_residues(false,model) > 0)
				{
					fprintf(stderr,"%s> Error, missing atom(s) present in %s !!! Forcing exit!\n", prog, pdbids[ipdb] );
					exit(1);
				}
				else
					printf("%s> All atoms according to CG-model=%d are present!\n", prog, model);

				// Compute contacts for given PDB structure (automatic memory allocation)
				if(dimensions == 4)
					icont = contactPDB_OA(pdb, &contacts, cutoff, iaa, mapping, false, !nosas_switch);
				else
					icont = contactPDB(pdb, &contacts, cutoff, iaa, mapping, false, !nosas_switch);

				delete pdb;


				// KORP 3D energy function
				if(gmm_switch && !gmm_resample) // GMM-wise
				{
					if(dimensions==3) // 3D
					{
							if(fullgauss) // Full Gaussians
								energy = korpGMM3Df(contacts,icont,gmmf,refgmmf,mapping,smapping,fmapping,br,iaa,use_ji);
							else // Diagonal Gaussians
								energy = korpGMM3Dd(contacts,icont,gmmd,refgmmd,mapping,smapping,fmapping,br,iaa,nsmaps,use_ji);
					}
					else if(dimensions==4)
					{
						if(fullgauss) // Full Gaussians
							energy = korpGMM4Df(contacts,icont,gmmf,refgmmf,mapping,smapping,fmapping,br,iaa);
						else // Diagonal Gaussians
							energy = korpGMM4Dd(contacts,icont,gmmd,refgmmd,mapping,smapping,fmapping,br,iaa);
					}
					else // 6D
					{
							if(fullgauss) // Full Gaussians
								energy = korpGMM6Df(contacts,icont,gmmf,refgmmf,mapping,smapping,fmapping,br,iaa);
							else // Diagonal Gaussians
								energy = korpGMM6Dd(contacts,icont,gmmd,refgmmd,mapping,smapping,fmapping,br,iaa);
					}
				}
				else // Bin-wise
				{
					if(dimensions==3) // 3D
						energy = korp3D(contacts,icont,maps3D,meshes,mapping,smapping,fmapping,br,iaa,nsmaps,use_ji);
					else if(dimensions==4) // 4D
						energy = korp4D(contacts,icont,maps6D,ncells[0],nchis,mapping,smapping,fmapping,br,iaa); // Non-bonding = (nb2 < |i-j|)
					else // 6D
						energy = korp6D(contacts,icont,maps6D,meshes,mapping,smapping,fmapping,br,iaa); // Non-bonding = (nb2 < |i-j|)
				}

				printf("%s> %s Energy is %f\n%s>\n",prog,pdbids[ipdb],energy,prog);
				if(!noenergy_switch)
					fprintf(f_ener,"%16.16s %12.6f\n",pdbids[ipdb],energy);
				energies[ipdb] = energy;
				if(icont > 0) // Required because "pdb skipping"
					free(contacts);
			}
		}

		if(!noenergy_switch)
		{
			fclose(f_ener);

			if(colbypass > 0)
				sprintf(temp,"%s_bypass.txt",out_file);
			else
				sprintf(temp,"%s_korp.txt",out_file);
			printf( "%s> KORP energy file (plain-text) written: %s\n", prog, temp);
		}

		// ##############
		// # STATISTICS #
		// ##############

		// Initializations required for Benchmarking and Statistics (Z-scores, Near-Native selection from Decoys, etc...)
		float *decoys_energy_avg; // Array with the average energy of decoys for each target
		decoys_energy_avg = (float *) malloc( sizeof(float) * ntarget );
		for(int i=0; i<ntarget; i++)
			decoys_energy_avg[i] = 0.0;

		float *decoys_energy_low; // Array with the lowest energy of decoys for each target
		decoys_energy_low = (float *) malloc( sizeof(float) * ntarget );
		for(int i=0; i<ntarget; i++)
			decoys_energy_low[i] = 0.0;

		int *decoys_energy_lowi; // Array with the index of the lowest energy of decoys for each target
		decoys_energy_lowi = (int *) malloc( sizeof(int) * ntarget );
		for(int i=0; i<ntarget; i++)
			decoys_energy_lowi[i] = 0;

		int *decoys_score_besti; // Array with the global (decoy) index of the best score of decoys for each target
		decoys_score_besti = (int *) malloc( sizeof(int) * ntarget );
		for(int i=0; i<ntarget; i++)
			decoys_score_besti[i] = 0;

		int *target_score_besti; // Array with the local (target) index of the best score of decoys for each target
		target_score_besti = (int *) malloc( sizeof(int) * ntarget );
		for(int i=0; i<ntarget; i++)
			target_score_besti[i] = 0;

		float *decoys_energy_sig; // Array with the standard deviation (sigma) of the energy of decoys for each target
		decoys_energy_sig = (float *) malloc( sizeof(float) * ntarget );
		for(int i=0; i<ntarget; i++)
			decoys_energy_sig[i] = 0.0;

		float *natives_energy_avg; // Array with the average energy of native-like structures for each target
		natives_energy_avg = (float *) malloc( sizeof(float) * ntarget );
		for(int i=0; i<ntarget; i++)
			natives_energy_avg[i] = 0.0;

		float *natives_energy_sig; // Array with the standard deviation (sigma) of the energy of native-like structures for each target
		natives_energy_sig = (float *) malloc( sizeof(float) * ntarget );
		for(int i=0; i<ntarget; i++)
			natives_energy_sig[i] = 0.0;

		float *native_energy; // Array with the energy of native structures for each target
		native_energy = (float *) malloc( sizeof(float) * ntarget );
		for(int i=0; i<ntarget; i++)
			native_energy[i] = 0.0;

		float *all_lowest_scr; // Array with the average energy of decoys for each target
		all_lowest_scr = (float *) malloc( sizeof(float) * ntarget );
		for(int i=0; i<ntarget; i++)
			all_lowest_scr[i] = 0.0;

		// Open for writing output statistics file
		FILE *f_plot; // Plots file
		if(gplot_switch)
		{
			sprintf(temp,"%s_%03d_%s.gp",out_file,1,targetids[0]);

			if( !(f_plot = fopen(temp,"w") ) )
			{
				printf( "%s> Error, I can't write into %s text file! Forcing exit!\n", prog, temp );
				exit(1);
			}

			// Writing output statistics file

			// Ploting Energies vs. GDT-TS score
			fprintf(f_plot,"set title \"%s %s %d\"\n unset key\n ",out_file,targetids[0],1);
			fprintf(f_plot,"set terminal jpeg size 640,480\n");
			fprintf(f_plot,"set xrange [0:*]\n");
			fprintf(f_plot,"set xlabel \"GDT-TS score\"\n");
			fprintf(f_plot,"set ylabel \"Energy [a.u.]\"\n");
			sprintf(temp,"%s_%03d_%s",out_file,1,targetids[0]); // Setting single output results file name
			fprintf(f_plot,"set output \"%s.jpg\"\n",temp);
			fprintf(f_plot,"plot \"-\" u 1:2 w p ps 0.2, \"-\" u 1:2 w p ps 1 lt 3\n");

//

		}

		int itarget;
		int oldindex = 0;
		int currndecoy = 0;
		int currnnative = 0;
		float decoy_lowest = 9e12;
		float decoy_best = 0.0;
		float all_lowest = 9e12;
		for(int n=0; n<npdbs; n++)
		{
			itarget = pdbindex[n]; // select current target index

			if(itarget != oldindex) // if next target
			{
				decoys_energy_avg[itarget-1] /= (float) currndecoy; // compute average for decoys energy
				decoys_energy_low[itarget-1] = decoy_lowest; // compute average for decoys
				if(currnnative == 0) // if No near-native structures (like in iTasser benchmark II)
					natives_energy_avg[itarget-1] = native_energy[itarget-1]; // use native energy instead
				else
					natives_energy_avg[itarget-1] /= (float) currnnative; // compute average for native-likes
				currndecoy = 0; // reset
				currnnative = 0; // reset
				decoy_lowest = 9e12; // reset
				decoy_best = 0.0; // reset
				all_lowest = 9e12; // reset

				if(gplot_switch)
				{
					fprintf(f_plot,"e\n1.0 %10.4f\ne\n", native_energy[itarget-1]); // Dump native energy of previous target
					fclose(f_plot);

					sprintf(temp,"%s_%03d_%s.gp",out_file,itarget+1,targetids[itarget]);
					if( !(f_plot = fopen(temp,"w") ) )
					{
						printf( "%s> Error, I can't write into %s text file! Forcing exit!\n", prog, temp );
						exit(1);
					}

					// Writing output statistics file

					// Ploting Energies vs. GDT-TS score
					fprintf(f_plot,"set title \"%s %s %d\"\n unset key\n ",out_file,targetids[itarget],itarget+1);
					fprintf(f_plot,"set terminal jpeg size 640,480\n");
					fprintf(f_plot,"set xrange [0:*]\n");
					fprintf(f_plot,"set xlabel \"GDT-TS score\"\n");
					fprintf(f_plot,"set ylabel \"Energy [a.u.]\"\n");
					sprintf(temp,"%s_%03d_%s",out_file,itarget+1,targetids[itarget]); // Setting single output results file name
					fprintf(f_plot,"set output \"%s.jpg\"\n",temp);
					fprintf(f_plot,"plot \"-\" u 1:2 w p ps 0.2, \"-\" u 1:2 w p ps 1 lt 3\n");

				}

				oldindex = itarget; // update old
			}

			if(pdbtype[n] == 'D') // if Decoy
			{
				decoysener[itarget][currndecoy] = energies[n]; // store energy for current decoy
				decoysscr[itarget][currndecoy] = pdbscr[n]; // store score for current decoy

				if(decoy_lowest > energies[n])
				{
					decoy_lowest = energies[n]; // store lowest energy for current decoy
					decoys_energy_lowi[itarget] = n; // store index of the lowest energy for current target
				}
				if(decoy_best < pdbscr[n])
				{
					decoy_best = pdbscr[n]; // store best score for current target
					decoys_score_besti[itarget] = n; // store global (decoy) index of the best score for current target
					target_score_besti[itarget] = currndecoy; // store local (target) index of the best score for current target
				}
				decoys_energy_avg[itarget] += energies[n];

				if(all_lowest > energies[n]) // Here it only considers Decoys...
				{
					all_lowest = energies[n]; // store lowest energy for current target
					all_lowest_scr[itarget] = pdbscr[n];// store lowest energy score for current target
				}

				currndecoy++; // count number of decoys for current target
			}
			else if(pdbtype[n] == 'R') // if Relaxed (Native-like)
			{
				natives_energy_avg[itarget] += energies[n];
				currnnative++;
			}
			else if(pdbtype[n] == 'N') // if Native
			{
				native_energy[itarget] = energies[n];

				if(include_native) // To consider native structure as decoy for near-native (>scrthr) detection
					if(all_lowest > energies[n])
					{
						all_lowest = energies[n]; // store lowest energy for current model
						all_lowest_scr[itarget] = pdbscr[n];// store lowest energy score for current model
					}
			}
			else
			{
				fprintf(stderr,"Sorry, some error occurred computing statistics 1 ... Forcing exit!\n");
				exit(1);
			}

			if(gplot_switch)
				fprintf(f_plot,"%10.4f %10.4f\n", pdbscr[n], energies[n]);
		}

		if(gplot_switch)
		{
			fprintf(f_plot,"e\n1.0 %10.4f\ne\n", native_energy[itarget]); // Dump native energy of last target
			fclose(f_plot);
		}

		itarget++;
		decoys_energy_avg[itarget-1] /= (float) currndecoy; // compute average for decoys energy

		if(currnnative == 0 || override_relaxed) // if No near-native structures (like in iTasser benchmark II)
			natives_energy_avg[itarget-1] = native_energy[itarget-1]; // use native energy instead
		else
			natives_energy_avg[itarget-1] /= (float) currnnative; // compute average for native-likes
		decoys_energy_low[itarget-1] = decoy_lowest; // compute average for decoys

		oldindex = 0;
		currndecoy = 0;
		currnnative = 0;
		for(int n=0; n<npdbs; n++)
		{
			itarget = pdbindex[n]; // select current target index

			if(itarget != oldindex) // if next target
			{
				decoys_energy_sig[itarget-1] = sqrtf( decoys_energy_sig[itarget-1] / currndecoy ); // compute standard deviation for decoys
				if(currnnative > 0)
					natives_energy_sig[itarget-1] = sqrtf( natives_energy_sig[itarget-1] / (float)currnnative ); // compute standard deviation for native-likes
				else
					natives_energy_sig[itarget-1] = 0.0; // To avoid NAN output
				oldindex = itarget; // update old
				currndecoy = 0; // reset
				currnnative = 0; // reset
			}

			if(pdbtype[n] == 'D') // if Decoy
			{
				decoys_energy_sig[itarget] += powf(decoys_energy_avg[itarget] - energies[n], 2);
				currndecoy++; // count number of decoys for current target
			}
			else if(pdbtype[n] == 'R') // if Relaxed (Native-like)
			{
				natives_energy_sig[itarget] += powf(natives_energy_avg[itarget] - energies[n], 2);
				currnnative++;
			}
		}
		itarget++; // MON: move this below... and change indices...
		decoys_energy_sig[itarget-1] = sqrtf( decoys_energy_sig[itarget-1] / currndecoy ); // compute standard deviation for decoys
		if(currnnative>0)
			natives_energy_sig[itarget-1] = sqrtf( natives_energy_sig[itarget-1] / (float)currnnative ); // compute standard deviation for native-likes
		else
			natives_energy_sig[itarget-1] = 0.0;

		// Dump target names with at least one decoy better than selected "better_targets" threshold and exit
		if(better_targets>0.0)
		{
			fprintf(stdout,"# Counting the number decoys scoring better than %.2f for every target\n",better_targets);
			fprintf(stdout,"# %-10s %2s%4.2f\n","Target_ID","#>",better_targets);
			for(int j=0; j<ntarget; j++)
			{
				int nbetter = 0; // counter for the number of better decoys than threshold
				for(int k=0; k<ndecoys[j]; k++)
					if( decoysscr[j][k] > better_targets )
						nbetter++; // counting number of better decoys than threshold
				fprintf(stdout,"%-12s %6d\n",targetids[j],nbetter);
			}
			exit(0);
		}

		int **isde = (int **) malloc(sizeof(int *) * ntarget); // Allocate memory for the corresponding sorted indices
		float ***sde = (float ***) malloc(sizeof(float **) * ntarget); // Allocate memory for the sorted decoy energies
		float *rcorr = (float *) malloc(sizeof(float) * ntarget); // Pearson's correlation coefficient array
		float *zcorr = (float *) malloc(sizeof(float) * ntarget); // Weighted Mean Pearson's correlation coefficient array
		float *loss =  (float *) malloc(sizeof(float) * ntarget); // Compute Score Loss (score difference between best and lowes-energy decoys)
		for(int i=0; i<ntarget; i++) // screen targets
		{
			sde[i] = (float **) malloc(sizeof(float *) * ndecoys[i]);
			isde[i] = (int *) malloc(sizeof(int) * ndecoys[i]);
			for(int j = 0; j < ndecoys[i]; j++)
			{
				sde[i][j] = &decoysener[i][j]; // Load each array to be sorted with the corresponding pointers to the values (original array not modified)
				isde[i][j] = j; // indices array must be pre-loaded with indices
			}

			quicksort(sde[i], 0, ndecoys[i]-1, isde[i]); // Quick sort algorithm
			for(int j = 0; j < ndecoys[i]; j++)
				fprintf(stderr,"%.0f ",*sde[i][j]);

			// Compute Pearson's correlation between decoy energies and scores ("r" correlation factor)
			rcorr[i] = -corrPearson(decoysener[i],decoysscr[i],ndecoys[i]);
			zcorr[i] = logf( (1+rcorr[i]) / (1-rcorr[i]) ) / 2; // the weighted mean correlation is additive

			// Compute Score Loss (score difference between best and lowest-energy decoys)
			// Loss is an Averaged GDT_TS (or TMscore) percentage loss [%]
			loss[i] = 100 * (pdbscr[ decoys_score_besti[i] ] - pdbscr[ decoys_energy_lowi[i] ]);
		}

		// Open for writing output statistics file
		FILE *f_scr; // Profile with the number of targets identified by gradually increasing score cutoffs (GDT-TS).
		sprintf(temp,"%s_score.txt",out_file);
		if( !(f_scr = fopen(temp,"w") ) )
		{
			printf( "%s> Error, I can't write into %s text file! Forcing exit!\n", prog, temp );
			exit(1);
		}

		int nbest = 5;
		int ndetected = 0; // best-1
		int ndetected2 = 0; // best-5
		int ndetected3 = 0; // upper-bound
		int ndiffint = 4; // Number of "Integrated Differences"
		char curvint[] = { 0, 100,  50, 100,  70, 100,  40, 60 }; // Curve integration intervals [% units]
		float diffint[] = { 0.0, 0.0, 0.0, 0.0 }; // Integrated difference for the "curvint" intervals (Area units) for best-1
		float diffint2[] = { 0.0, 0.0, 0.0, 0.0 }; // Integrated difference for the "curvint" intervals (Area units) for best-5
		float maxdiff[] = { 0.0, 0.0, 0.0, 0.0 }; // Normalization factors for Integrated Difference (maximum area under best possible curve)
		float myscr;

		fprintf(f_scr,"%6s %5s %4s%d %5s\n","#Score","best1","best",nbest,"maxim");
		for(int i=0; i<100; i++)
		{
			myscr = i*0.01;
			ndetected = 0;
			ndetected2 = 0;
			ndetected3 = 0;
			for(int j=0; j<ntarget; j++)
			{
				if( decoysscr[j][ isde[j][0] ] > myscr ) // If best energy decoy has a better score than current cutoff ("myscr")
					ndetected++;
				for(int k=0; k<nbest; k++)
					if( decoysscr[j][ isde[j][k] ] > myscr ) // If "nbest"-th best energy decoy has a better score than current cutoff ("myscr")
					{
						ndetected2++;
						break;
					}
				for(int k=0; k<ndecoys[j]; k++)
					if( decoysscr[j][ isde[j][k] ] > myscr ) // Compute the maximum reachable...
					{
						ndetected3++;
						break;
					}
			}

			fprintf(f_scr,"%6.4f %5d %5d %5d\n",myscr,ndetected,ndetected2,ndetected3);

			for(int x=0; x<ndiffint; x++)
			{
				if(i >= curvint[x*2] && i < curvint[x*2+1])
				{
					diffint[x] += (float)(ndetected3-ndetected)/100; // best-1
					diffint2[x] += (float)(ndetected3-ndetected2)/100; // best-5
					maxdiff[x] += (float)ndetected3/100; // Maximum area reachable
				}
			}
		}

		// Normalization and transform into %
		for(int x=0; x<ndiffint; x++)
		{
			if(maxdiff[x] > 0) // MON: por si acaso...
			{
				diffint[x] *= 100/maxdiff[x]; // Normalization and % transform
				diffint2[x] *= 100/maxdiff[x]; // Normalization and % transform
			}
		}

		fclose(f_scr);
		fprintf(stderr, "%s> Other scores computed and saved into %s\n", prog, temp);

		// Open for writing output statistics file
		FILE *f_stat; // Binary contacts file
		sprintf(temp,"%s_stat.txt",out_file);
		if( !(f_stat = fopen(temp,"w") ) )
		{
			printf( "%s> Error, I can't write into %s text file! Forcing exit!\n", prog, temp );
			exit(1);
		}

		fprintf(stderr, "%s> Dump header \n", prog);
		fprintf(stderr, "%s> Computing statistics... ntarget= %d \n", prog, ntarget);
		fprintf(f_stat,"#%10s %10s %10s %10s %10s %10s %10s %8s %8s %4s %1s%4.2f %4s %4s %5s %7s %7s %4s\n","TARGET","Edecoy_avg","Edecoy_sig","Edecoy_low"
				,"Enat_avg","Enat_sig","Enative","ZscoreN","ZscoreD","IsID",">",scrthr,"bstD","rank","%rank","rcorr","zcorr","loss");
		fprintf(stderr,"#%10s %10s %10s %10s %10s %10s %10s %8s %8s %4s %1s%4.2f %4s %4s %5s %7s %7s %4s\n","TARGET","Edecoy_avg","Edecoy_sig","Edecoy_low"
				,"Enat_avg","Enat_sig","Enative","ZscoreN","ZscoreD","IsID",">",scrthr,"bstD","rank","%rank","rcorr","zcorr","loss");

		int isid = 0;
		int isgood = 0;
		int isbest = 0;
		int tisid = 0;
		int tisgood = 0;
		int tisbest = 0;
		int rank = 0; // Rank of the best scoring model (after sorting by energy)
		int nrankless = 5; // Number of ranks-less-than
		int rankless[] = { 0, 0, 0, 0, 0}; // Number of cases with rank less than "rankthrs"
		float rankr = 0.0; // Percentage of decoys above the best one (some kind of Rank relative to the total number of decoys)
		float rankthrs[] = {1.0, 5.0, 10.0, 20.0, 50.0}; // % thresholds for ranks-less-than (or equal)
		float zscoreN = 0.0;
		float zscoreD = 0.0;
		float tzscoreN = 0.0;
		float tzscoreD = 0.0;
		float trcorr = 0.0;
		float tzcorr = 0.0;
		float azcorr = 0.0;
		float tloss = 0.0;
		float trank = 0.0;
		float trankr = 0.0;
		int agrees[10]; // Total number of agrees
		int nagrees[10]; // Number of cases (agree yes or not)
		int agrees2D[10][10]; // Total number of agrees Map-wise
		int nagrees2D[10][10]; // Number of cases Map-wise (agree yes or not)
		int myk,myl;
		for(int a = 0; a < 10; a++) // Initializations
		{
			agrees[a] = 0;
			nagrees[a] = 0;
			for(int b = 0; b < 10; b++) // Initializations
			{
				agrees2D[a][b] = 0;
				nagrees2D[a][b] = 0;
			}
		}
		for(int t=0; t<ntarget; t++) // Screen targets
		{
			zscoreN = (decoys_energy_avg[t]-natives_energy_avg[t])/decoys_energy_sig[t];
			tzscoreN += zscoreN;
			zscoreD = (decoys_energy_avg[t]-energies[decoys_score_besti[t]])/decoys_energy_sig[t];
			tzscoreD += zscoreD;

			if(decoys_energy_low[t] > natives_energy_avg[t])
				isid = 1; // Native identified
			else
				isid = 0; // not identified
			tisid += isid;

			if(all_lowest_scr[t] >= scrthr)
				isgood = 1; // Score > 0.8 identified
			else
				isgood = 0; // not identified
			tisgood += isgood;

			if(decoys_energy_lowi[t] ==	decoys_score_besti[t])
				isbest = 1; // The best energy decoy is the best scoring as well
			else
				isbest = 0; // it is not
			tisbest += isbest;

			for(int k=0; k<ndecoys[t]; k++)
			{
				if( target_score_besti[t] == isde[t][k] ) // If best-score-index is equal to the k-th sorted-decoy-energy
				{
					rank = k;
					break;
				}
			}
			rankr = 100.0 * (float)rank / (float)ndecoys[t]; // Percentage of decoys above the best one.
			rank++; // to begin by 1 instead of 0

			for(int k=0; k<nrankless; k++)
			{
				if(rankthrs[k] >= rankr)
					rankless[k]++;
			}

			trank += (float)rank;
			trankr += rankr;
			trcorr += rcorr[t];
			tzcorr += zcorr[t];
			tloss += loss[t];

			// Agreement score stuff
			for(int a = 0; a < 10; a++)
				for(int k=0; k<ndecoys[t]; k++) // screen k-decoys
					for(int l=k+1; l<ndecoys[t]; l++) // screen l-decoys
					{
						// Agreement score
						if(decoysscr[t][k] > (float)a*0.1 && decoysscr[t][l] > (float)a*0.1)
						{
							// Binary test: Check whether energy for current target/decoy and score for current target/decoy agree
							if(decoysener[t][k] < decoysener[t][l] && decoysscr[t][k] > decoysscr[t][l]) // if they agree
								agrees[a]++;
							if(decoysener[t][k] > decoysener[t][l] && decoysscr[t][k] < decoysscr[t][l]) // if they agree
								agrees[a]++;
							nagrees[a]++;
						}

						// Agreement matrix
						if(decoysscr[t][k] < 1.0)
							myk = (int)(decoysscr[t][k]*10.0);
						else
							myk = 9;
						if(decoysscr[t][l] < 1.0)
							myl = (int)(decoysscr[t][l]*10.0);
						else
							myl = 9;
						// MON: 1N13B_0_1.pdb in 3DRobot has 1.0000 GDT-TS score... this leads to bug, change to 0.99999
						// Bug fixed: when the score was 1.0000, the index overflows...

						// Binary test: Check whether energy for current target/decoy and score for current target/decoy agree
						if(decoysener[t][k] < decoysener[t][l] && decoysscr[t][k] > decoysscr[t][l]) // if they agree
							agrees2D[myk][myl]++;
						if(decoysener[t][k] > decoysener[t][l] && decoysscr[t][k] < decoysscr[t][l]) // if they agree
							agrees2D[myk][myl]++;
						nagrees2D[myk][myl]++;
					}

			// For screen
			fprintf(stderr,"%4s %3d %10.2f %10.2f %10.2f %10.2f %10.2f %10.2f %8.4f %8.4f %4d %5d %4d %4d %5.1f %7.4f %7.4f %4.1f\n"
					,targetids[t],t+1,decoys_energy_avg[t],decoys_energy_sig[t],decoys_energy_low[t],
					natives_energy_avg[t],natives_energy_sig[t],native_energy[t],zscoreN,zscoreD,
					isid,isgood,isbest,rank,rankr,rcorr[t],zcorr[t],loss[t]);

			// For output statistics file
			fprintf(f_stat,"%4s %3d %10.2f %10.2f %10.2f %10.2f %10.2f %10.2f %8.4f %8.4f %4d %5d %4d %4d %5.1f %7.4f %7.4f %4.1f\n"
					,targetids[t],t+1,decoys_energy_avg[t],decoys_energy_sig[t],decoys_energy_low[t],
					natives_energy_avg[t],natives_energy_sig[t],native_energy[t],zscoreN,zscoreD,
					isid,isgood,isbest,rank,rankr,rcorr[t],zcorr[t],loss[t]);
		}
		tzscoreN /= (float) ntarget;
		tzscoreD /= (float) ntarget;
		trcorr /= (float) ntarget;
		tzcorr /= (float) ntarget;
		azcorr = (float) (exp(tzcorr)-exp(-tzcorr)) / (exp(tzcorr)+exp(-tzcorr));
		tloss /= (float) ntarget; // The Loss is an Averaged GDT_TS (or TMscore) percentage loss [%].
		trank /= (float) ntarget;
		trankr /= (float) ntarget;
		fprintf(f_stat,"#%8s %10s %10s %10s %10s %10s %10s %8.4f %8.4f %4d %5d %4d %4.1f %5.1f %7.4f %7.4f %4.1f\n","AVERAGE","","",""
				,"","","",tzscoreN,tzscoreD,tisid,tisgood,tisbest,trank,trankr,trcorr,azcorr,tloss);
		printf("#%8s %10s %10s %10s %10s %10s %10s %8.4f %8.4f %4d %5d %4d %4.1f %5.1f %7.4f %7.4f %4.1f\n","AVERAGE","","",""
				,"","","",tzscoreN,tzscoreD,tisid,tisgood,tisbest,trank,trankr,trcorr,azcorr,tloss);

		fprintf(f_stat,"#\n#%12s  %3d-%3d %3d-%3d %3d-%3d %3d-%3d  %3d-%3d %3d-%3d %3d-%3d %3d-%3d\n","Score-Range"
				,curvint[0],curvint[1],curvint[2],curvint[3],curvint[4],curvint[5],curvint[6],curvint[7]
				,curvint[0],curvint[1],curvint[2],curvint[3],curvint[4],curvint[5],curvint[6],curvint[7]);
		fprintf(f_stat,"#%12s  %7.3f %7.3f %7.3f %7.3f  %7.3f %7.3f %7.3f %7.3f\n","Int.Diff.[%]"
				,diffint[0],diffint[1],diffint[2],diffint[3],diffint2[0],diffint2[1],diffint2[2],diffint2[3]);

		fprintf(f_stat,"#\n#%18s ","Rank% < or =  ");
		for(int k=0; k<nrankless; k++)
			fprintf(f_stat," %4.1f%% %7s",rankthrs[k],"");
		fprintf(f_stat,"\n#%18s ","Targets, # (%)  ");
		for(int k=0; k<nrankless; k++)
			fprintf(f_stat," %4d (%4.1f%%) ",rankless[k],100*(float)rankless[k]/(float)ntarget);
		fprintf(f_stat,"\n");

		fprintf(f_stat,"\n        Score:");
		for(int a = 0; a < 10; a++)
			fprintf(f_stat,"     >%3.1f",(float)a*0.1);
		fprintf(f_stat,"\nAgreement [%%]:");
		for(int a = 0; a < 10; a++)
			fprintf(f_stat," %8.5f",100.0*(float)agrees[a]/(float)nagrees[a]);
		fprintf(f_stat,"\n          [#]:");
		for(int a = 0; a < 10; a++)
			fprintf(f_stat," %8d",nagrees[a]);
		fprintf(f_stat,"\n");

		fprintf(f_stat,"\nAgreement Matrix [%%]: (* if no cases)\n");
		fprintf(f_stat,"Score");
		for(int a = 0; a < 10; a++)
			fprintf(f_stat," %5.1f",(float)(a+1)/10);
		fprintf(f_stat,"\n");
		for(int k = 0; k < 10; k++)
		{
			fprintf(f_stat,"%5.1f",(float)(k+1)/10);
			for(int l = 0; l < k; l++)
				fprintf(f_stat," %5s", "-");
			for(int l = k; l < 10; l++)
				if(nagrees2D[k][l]>0) // Avoids NaN error...
					fprintf(f_stat," %5.1f",100.0*(float)agrees2D[k][l]/(float)nagrees2D[k][l]);
				else
					fprintf(f_stat," %5s", "*");
			fprintf(f_stat,"\n");
		}
		fprintf(f_stat,"\n");


		fclose(f_stat);
		fprintf(stderr, "%s> Statistics computed and stored into %s\n", prog, temp);

		// ##################
		// # END STATISTICS #
		// ##################
	}

	return 0;
}

// ############
// # MAIN END #
// ############
// --------------------------------------------------------------------------------------------------------------------------------------

// Initializing frames mapping
void initFrames(char frame_model, char ***p_mapping)
{
	switch(frame_model)
	{
	case 10:  // 1-frame/aa using CA for distance-checking
		printf("Frame model %d => 1-frame/aa using CA for distances and N,C for frames\n",frame_model);
		model = 0;
		aas = aasAA;
		nft = nftAA; // number of frame types
		fras = frasAA;
		nintres = nintresAA;
		nintfra = nintfraAA;
		*p_mapping = mappingAA;
		break;
	case 11: // 1-frame/aa using CB for distance-checking
		printf("Frame model %d => 1-frame/aa using CB for distance and N,C for frames\n",frame_model);
		model = 1;
		aas = aasAA;
		fras = frasAA;
		nintres = nintresAA;
		nintfra = nintfraAA;
		*p_mapping = mappingAACB;
		break;
	case 12: // 1-frame/aa using O for distance-checking
		printf("Frame model %d => 1-frame/aa using O for distances and N,C for frames\n",frame_model);
		model = 1;
		aas = aasAA;
		fras = frasAA;
		nintres = nintresAA;
		nintfra = nintfraAA;
		*p_mapping = mappingAAO;
		break;
	case 13: // 1-frame/aa using C for distance-checking
		printf("Frame model %d => 1-frame/aa using C for distances and N,CA for frames\n",frame_model);
		model = 0;
		aas = aasAA;
		fras = frasAA;
		nintres = nintresAA;
		nintfra = nintfraAA;
		*p_mapping = mappingAAC;
		break;
	case 14: // 1-frame/aa using N for distance-checking
		printf("Frame model %d => 1-frame/aa using N for distances and CA,C for frames\n",frame_model);
		model = 0;
		aas = aasAA;
		fras = frasAA;
		nintres = nintresAA;
		nintfra = nintfraAA;
		*p_mapping = mappingAAN;
		break;
	case 20: // 2-frames/aa using CA (core-frame) and C (peptide-frame) for distance-checking
		printf("Frame model %d => 2-frames/aa: Core (CA for distances and N,C for frames) and Peptide (C for dist. and CA,O for frames)\n",frame_model);
		model = 1;
		aas = aasAA;
		nft = nftAP; // number of frame types
		fras = frasAP;
		nintres = nintresAP;
		nintfra = nintfraAP;
		*p_mapping = mappingAP_CAC;
		break;
	case 21: // 2-frames/aa using CB (core-frame) and O (peptide-frame) for distance-checking
		printf("Frame model %d => 2-frames/aa: Core (CB for distances and N,C for frames) and Peptide (O for dist. and CA,C for frames)\n",frame_model);
		model = 1;
		aas = aasAA;
		nft = nftAP; // number of frame types
		fras = frasAP;
		nintres = nintresAP;
		nintfra = nintfraAP;
		*p_mapping = mappingAP_CBO;
		break;
	case 22: // 2-frames/aa using CA (core-frame) and O (peptide-frame) for distance-checking
		printf("Frame model %d => 2-frames/aa: Core (CA for distances and N,C for frames) and Peptide (O for dist. and CA,C for frames)\n",frame_model);
		model = 1;
		aas = aasAA;
		nft = nftAP; // number of frame types
		fras = frasAP;
		nintres = nintresAP;
		nintfra = nintfraAP;
		*p_mapping = mappingAP_CAO;
		break;
	case 26: // 2-frames/aa: O:CA/C (O for distances and CA,C for frames), N:CA/CB (N for dist. and CA,CB for fram.)
		printf("Frame model %d => 2-frames/aa: O:CA/C (O for distances and CA,C for frames), N:CA/CB (N for dist. and CA,CB for fram.)\n",frame_model);
		model = 1;
		aas = aasAA;
		nft = 2; // number of frame types
		fras = frasAP;
		nintres = nintresAP;
		nintfra = nintfraAP;
		*p_mapping = mappingAP_ON;
		break;

	case 36: // 3-frames/aa: O:CA/C (O for distances and CA,C for frames), N:CA/CB (N for dist. and CA,CB for fram.), CB:N/CA (CB for dist. and N/CA for fram.)
		printf("Frame model %d => 3-frames/aa: O:CA/C (O for distances and CA,C for frames), N:CA/CB (N for dist. and CA,CB for fram.), CB:N/CA (CB for dist. and N/CA for fram.)\n",frame_model);
		model = 1;
		aas = aasAA;
		nft = 3; // number of frame types
		fras = frasAP;
		nintres = nintresAP;
		nintfra = nintfraAP;
		*p_mapping = mappingAP_ONCB;
		break;

	case 55: // 5 Frames/aa:  1:CA/N^C, 2:C/CA^O, 4:O/CA^C 4:N/CA^C, and 5:CB/N^C (Distance/Frame)
		printf("Frame model %d => 5-frames/aa: 1:CA/N^C, 2:C/CA^O, 4:O/CA^C 4:N/CA^C, and 5:CB/N^C (Distance/Frame)\n",frame_model);
		model = 1;
		aas = aasAA;
		nft = nft5F; // number of frame types
		fras = fras5F;
		nintres = nintres5F;
		nintfra = nintfra5F;
		*p_mapping = mapping5F;
		break;
	case 51: // 5-frames/aa: 1:N/C-1, 2:CA/N, 3:C/CA, 4:O/C, and 5:CB/CA (Distance/Frame) (Only valid for Order_AVE's 4D method)"
		printf("Frame model %d => 5-frames/aa: 1:N/C-1, 2:CA/N, 3:C/CA, 4:O/C, and 5:CB/CA (Distance/Frame) (Only valid for 4D)\n",frame_model);
		model = 1;
		dimensions = 4; // This frame model is exclusive for 4D
		aas = aasAA;
		nft = nftOA; // number of frame types
		fras = frasOA;
		nintres = nintresOA;
		nintfra = nintfraOA;
		*p_mapping = mappingOA;
		break;
	case 54: // 4-frames/aa: 1:N/C-1, 2:CA/N, 3:C/CA, and 4:O/C (Distance/Frame) (Only valid for Order_AVE's 4D method)"
		printf("Frame model %d => 4-frames/aa: 1:N/C-1, 2:CA/N, 3:C/CA, and 4:O/C (Distance/Frame) (Only valid for 4D)\n",frame_model);
		model = 1;
		dimensions = 4; // This frame model is exclusive for 4D
		aas = aasAA;
		nft = nft4Df54; // number of frame types
		fras = fras4Df54;
		nintres = nintres4Df54;
		nintfra = nintfra4Df54;
		*p_mapping = mapping4Df54;
		break;
	case 52: // 2-frames/aa: 1:N/C-1 and 4:O/C (Distance/Frame) (Only valid for Order_AVE's 4D method)"
		printf("Frame model %d => 2-frames/aa: 1:N/C-1 and 4:O/C (Distance/Frame) (Only valid for 4D)\n",frame_model);
		model = 1;
		dimensions = 4; // This frame model is exclusive for 4D
		aas = aasAA;
		nft = nft4Df52; // number of frame types
		fras = fras4Df52;
		nintres = nintres4Df52;
		nintfra = nintfra4Df52;
		*p_mapping = mapping4Df52;
		break;
	case 50: // 1-frames/aa: 1:CA/N (Distance/Frame) (Only valid for Order_AVE's 4D method)"
		printf("Frame model %d => 1-frame/aa: 1:CA/N (Distance/Frame) (Only valid for 4D)\n",frame_model);
		model = 1;
		dimensions = 4; // This frame model is exclusive for 4D
		aas = aasAA;
		nft = nft4Df50; // number of frame types
		fras = fras4Df50;
		nintres = nintres4Df50;
		nintfra = nintfra4Df50;
		*p_mapping = mapping4Df50;
		break;
	case 53: // 3-frames/aa: 1:N/C-1, 2:O/C, and 3:CB/CA (Distance/Frame) (Only valid for Order_AVE's 4D method)"
		printf("Frame model %d => 3-frames/aa: 1:N/C-1, 2:O/C, and 3:CB/CA (Distance/Frame) (Only valid for 4D)\n",frame_model);
		model = 1;
		dimensions = 4; // This frame model is exclusive for 4D
		aas = aasAA;
		nft = nft4Df53; // number of frame types
		fras = fras4Df53;
		nintres = nintres4Df53;
		nintfra = nintfra4Df53;
		*p_mapping = mapping4Df53;
		break;
	case 56: // 3-frames/aa: 1:N*/CA, 2:O/C, and 3:CB/CA (Distance/Frame) (Only valid for Order_AVE's 4D method)"
		printf("Frame model %d => 3-frames/aa: 1:N*/CA, 2:O/C, and 3:CB/CA (Distance/Frame) (Only valid for 4D)\n",frame_model);
		model = 1;
		dimensions = 4; // This frame model is exclusive for 4D
		aas = aasAA;
		nft = nft4Df56; // number of frame types
		fras = fras4Df56;
		nintres = nintres4Df56;
		nintfra = nintfra4Df56;
		*p_mapping = mapping4Df56;
		break;

	default:
		printf("Please, select a valid frame model! (you've entered %d)\n Forcing exit!\n",frame_model);
		exit(2);
		break;
	}
}
