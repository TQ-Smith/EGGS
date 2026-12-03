
// File: Interface.c
// Date: 13 May 2025
// Author: T. Quinn Smith
// Principal Investigator: Dr. Zachary A. Szpiech
// Purpose: Set user parameters from CLI.

#include "Interface.h"
#include <stdio.h>
#include "ketopt.h"
#include <unistd.h>
#include "kstring.h"
#include <ctype.h>
#include <errno.h>
#include <sys/time.h>

// Our help menu.
void print_help() {
    fprintf(stderr, "\n");
    fprintf(stderr, "EGGS v1.1.0\n");
    fprintf(stderr, "---------\n\n");
    fprintf(stderr, "Written by T. Quinn Smith\n");
    fprintf(stderr, "Principal Investigator: Zachary A. Szpiech\n");
    fprintf(stderr, "The Pennsylvania State University\n\n");
    fprintf(stderr, "Usage: eggs [OPTIONS]\n\n");
    fprintf(stderr, "Reads from stdin and writes to stdout by default.\n");
    fprintf(stderr, "OPTIONS:\n");
    fprintf(stderr, "    -h,--help                       Print help and exit.\n");
    fprintf(stderr, "    -e,--eigenstrat GENO,SNP,IND    Ignores all other options except -o. Reads in EIGENSTRAT/ANCESTRYMAP files\n");
    fprintf(stderr, "                                         and outputs VCF equivalent. Assumes all sites have REF and ALT alleles.\n");
    fprintf(stderr, "                                         No hash checking is performed as in ADMIXTOOLS.\n");
    fprintf(stderr, "    -u,--unphase    1,2             For 1, left and right alleles are swapped with a probability of 0.5\n");
    fprintf(stderr, "                                         For 2, left and right alleles are placed in ascending order.\n");
    fprintf(stderr, "    -p,--unpolarize DOUBLE          For each biallelic site, alleles are swapped with supplied probability.\n");
    fprintf(stderr, "    -s,--pseudohap                  Pseudohaploidize all samples. Automatically removes phase.\n");
    fprintf(stderr, "                                         When one allele is present for a sample, that allele is used.\n");
    fprintf(stderr, "    -g,--seqerr     DOUBLE          Simulate next-generation sequencing error. For biallelic sites, switch allele\n");
    fprintf(stderr, "                                         to other allele with probability DOUBLE. Ignored when -d or -s is used.\n");
    fprintf(stderr, "    -o,--out        STR             Basename to use for output files instead of stdout.\n");
    fprintf(stderr, "    -m,--mask       VCF             Filename to use as mask for missing genotypes.\n");
    fprintf(stderr, "                                         Number of records must be greater than input.\n");
    fprintf(stderr, "    -b,--beta       VCF/STR         Calculate mu/sigma of missingness per site from VCF or supply as\n");
    fprintf(stderr, "                                        values as \"mu,sigma\". Defines beta distribution for missingness.\n");
    fprintf(stderr, "    -r,--random     VCF             Calculates proportion of missing samples per site from file and uses that\n");
    fprintf(stderr, "                                        distribution to randomly introduce missing genotypes.\n");
    fprintf(stderr, "    -d,--deamin     STR             Two comma-seperated proportions \"prob1,prob2\" where prob1 is the probability\n");
    fprintf(stderr, "                                        the site is a transition and prob2 is the probability of deamination.\n");
    fprintf(stderr, "    -l,--length     INT             Only used with ms-style input. Sets length of segment in base-pairs.\n");
    fprintf(stderr, "                                        Default 1,000,000 base-pairs if not provided or invalid.\n");
    fprintf(stderr, "    -a,--hap                        Split diploid to separate samples.\n");
    fprintf(stderr, "                                        For ms-style input, lineages are their own sample in VCF output.\n");
    fprintf(stderr, "    -x,--ms                         Output ms-style replicates. Cannot use missing data options.\n");
    fprintf(stderr, "                                        If a genotype is missing, then the ancestral is used. If multiallelic VCF site,\n");
    fprintf(stderr, "                                        then any alternative alleles are treated as derived.\n");
    fprintf(stderr, "    -t,--stats                      Print summary statistics for missingness at the individual and locus level.\n");
    fprintf(stderr, "                                        With -o, produce .ind.tsv and .loci.tsv files.\n");
    fprintf(stderr, "                                        Ignore other options. Only used with VCF input.\n");
    fprintf(stderr, "    -k,--keep                       Keep INFO tags in header and in VCF records.\n");
    fprintf(stderr, "    --seed          INT             Seed for the random number generator, an integer in [0, 4294967295].\n");
    fprintf(stderr, "                                        Default is drawn from the clock and process ID. The seed used\n");
    fprintf(stderr, "                                        is written to the VCF header as ##eggsSeed.\n");
    fprintf(stderr, "\n");
}

// --seed has no short form, so it gets a value outside the ASCII range.
#define OPT_SEED 300

// Our options.
static ko_longopt_t long_options[] = {
    {"help",            ko_no_argument,         'h'},
    {"eigenstrat",      ko_required_argument,   'e'},
    {"unphase",         ko_required_argument,   'u'},
    {"unpolarize",      ko_required_argument,   'p'},
    {"pseudohap",       ko_no_argument,         's'},
    {"out",             ko_required_argument,   'o'},
    {"mask",            ko_required_argument,   'm'},
    {"beta",            ko_required_argument,   'b'},
    {"random",          ko_required_argument,   'r'},
    {"length",          ko_required_argument,   'l'},
    {"hap",             ko_no_argument,         'a'},
    {"deamin",          ko_required_argument,   'd'},
    {"ms",              ko_no_argument,         'x'},
    {"stats",           ko_no_argument,         't'},
    {"keep",            ko_no_argument,         'k'},
    {"seqerr",          ko_required_argument,   'g'},
    {"seed",            ko_required_argument,   OPT_SEED},
    {0, 0, 0}
};

// Check if eigen files exists.
bool doesExist(char* fileNames) {
    char* files = strdup(fileNames);
    char* genoFile = strtok(files, ",");
    char* snpFile = strtok(NULL, ",");
    char* indFile = strtok(NULL, ",");
    bool exist = (access(genoFile, F_OK) == 0) && (access(snpFile, F_OK) == 0) && (access(indFile, F_OK) == 0);
    free(files);
    return exist;
}

// Parse the --seed argument.
// Accepts:
//  const char* arg -> The string given to --seed.
//  unsigned long* seed -> Set to the parsed value.
// Returns: 0, if arg is an integer in [0, 4294967295]. -1, otherwise.
int parse_seed(const char* arg, unsigned long* seed) {
    // strtoul accepts a sign and leading whitespace, so require the first character to be a digit.
    if (arg == NULL || !isdigit((unsigned char) arg[0]))
        return -1;
    char* end = NULL;
    errno = 0;
    unsigned long long value = strtoull(arg, &end, 10);
    if (errno != 0 || *end != '\0' || value > 4294967295ULL)
        return -1;
    *seed = (unsigned long) value;
    return 0;
}

// Default seed when --seed is not given. Uses the clock in microseconds and the process ID,
//  so runs started in the same second (e.g., a job array) still get different seeds.
//  The two are mixed with the splitmix64 finalizer and the low 32 bits are kept,
//  since GSL's mt19937 only uses 32 bits of the seed.
// Returns: unsigned long, the seed in [0, 4294967295].
unsigned long default_seed(void) {
    struct timeval tv;
    gettimeofday(&tv, NULL);
    unsigned long long x = (unsigned long long) tv.tv_sec * 1000000ULL + (unsigned long long) tv.tv_usec;
    x ^= (unsigned long long) getpid() << 40;
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return (unsigned long) (x & 0xffffffffULL);
}

// Accepts parsed parameters from user and ensures they are valid.
// Returns: 0, if valid. -1, if invalid.
int check_configuration(EggsConfig_t* eggsConfig) {
    // Cannot use mask, beta, or random genotypes together.
    int numSet = (int) (eggsConfig -> randomMissing != NULL) + (int) (eggsConfig -> maskFile != NULL) + (int) (eggsConfig -> betaMissing != NULL) + (int) (eggsConfig -> msOutput);
    if (numSet > 1) {
        fprintf(stderr, "Cannot use -m, -b, or -x options together. Exiting!\n");
        return -1;
    }
    // If eigenstrat files given, make sure it exists.
    if (eggsConfig -> eigenFiles != NULL && !doesExist(eggsConfig -> eigenFiles)) {
        fprintf(stderr, "-e %s do not exist. Three files must be given: GENO,SNP,IND Exiting!\n", eggsConfig -> eigenFiles);
        return -1;
    }
    // If mask files given, make sure it exists.
    if (eggsConfig -> maskFile != NULL && access(eggsConfig -> maskFile, F_OK) != 0) {
        fprintf(stderr, "-m %s does not exist. Exiting!\n", eggsConfig -> maskFile);
        return -1;
    }
    // Unphase mode.
    if (eggsConfig -> unphase != 0 && eggsConfig -> unphase != 1 && eggsConfig -> unphase != 2) {
        fprintf(stderr, "-u must be 1 or 2. Exiting!\n");
        return -1;
    }
    // If random file given, make sure it exists.
    if (eggsConfig -> randomMissing != NULL && access(eggsConfig -> randomMissing, F_OK) != 0) {
        fprintf(stderr, "-r %s does not exist. Exiting!\n", eggsConfig -> randomMissing);
        return -1;
    }
    // Cannot use -a and -x options together.
    if (eggsConfig -> hap && eggsConfig -> msOutput) {
        fprintf(stderr, "Cannot use -x and -a together. Exiting!\n");
        return -1;
    }
    // Valid sequencing error.
    if (eggsConfig -> seqerr < 0 || eggsConfig -> seqerr >= 1) {
        fprintf(stderr, "-g must be positive real number less than 1. Exiting!\n");
        return -1;
    }
    // Valid polarization probability.
    if (eggsConfig -> unpolarize < 0 || eggsConfig -> unpolarize >= 1) {
        fprintf(stderr, "-p must be positive real number less than 1. Exiting!\n");
        return -1;
    }
    // If beta was given and files does not exists, then parse values directly.
    if (eggsConfig -> betaMissing != NULL && access(eggsConfig -> betaMissing, F_OK) != 0) {
        char* meanstd = strdup(eggsConfig -> betaMissing);
        char* next  = NULL;
        eggsConfig -> meanMissing = strtod(meanstd, &next);
        // Ensure mean and stder were given seperated by a comma.
        if (meanstd == next || next[0] != ',') {
            fprintf(stderr, "-b must be given two positive real numbers seperated by a comma. Exiting!\n");
            free(meanstd);
            return -1;
        }
        eggsConfig -> stdMissing = strtod(next + 1, (char**) NULL);
        // Make sure mean and stder are valid for a beta distribution.
        if (eggsConfig -> meanMissing >= 1 || eggsConfig -> meanMissing <= 0 || eggsConfig -> stdMissing <= 0 || eggsConfig -> stdMissing * eggsConfig -> stdMissing >= eggsConfig -> meanMissing * (1 - eggsConfig -> meanMissing)) {
            fprintf(stderr, "-b must satisfy parameters for a beta distribution. Exiting!\n");
            free(meanstd);
            return -1;
        }
        free(meanstd);
    }
    // If deamination parameters where given.
    if (eggsConfig -> deamin != NULL) {
        char* deamin = strdup(eggsConfig -> deamin);
        char* next  = NULL;
        eggsConfig -> probTransition = strtod(deamin, &next);
        // Ensure both proportions were given seperated by a comma.
        if (deamin == next || next[0] != ',') {
            fprintf(stderr, "-d must be given two positive real numbers seperated by a comma. Exiting!\n");
            free(deamin);
            return -1;
        }
        eggsConfig -> probDeamination = strtod(next + 1, (char**) NULL);
        if (eggsConfig -> probDeamination >= 1 || eggsConfig -> probDeamination <= 0 || eggsConfig -> probTransition >= 1 || eggsConfig -> probTransition <= 0) {
            fprintf(stderr, "-d must be given two real numbers in (0, 1). Exiting!\n");
            free(deamin);
            return -1;
        }
        free(deamin);
    }
    return 0;
}

EggsConfig_t* init_eggs_configuration(int argc, char *argv[]) {

    const char *opt_str = "khxau:p:sto:m:r:l:b:d:e:g:";
    ketopt_t options = KETOPT_INIT;
    int c;

    // Make sure we can parse the options. If -h was given, print help menu.
    while ((c = ketopt(&options, argc, argv, 1, opt_str, long_options)) >= 0) {
        switch (c) {
            case ':': fprintf(stderr, "Error! Option %s is missing an argument! Exiting ...\n", argv[options.i - 1]); return NULL;
            case '?': fprintf(stderr, "Error! \"%s\" is unknown! Exiting ...\n", argv[options.i - 1]); return NULL;
        }
	}

    // Set configuration defaults.
    EggsConfig_t* eggsConfig = (EggsConfig_t*) calloc(1, sizeof(EggsConfig_t));
    eggsConfig -> eigenFiles = NULL;
    eggsConfig -> unphase = 0;
    eggsConfig -> unpolarize = 0;
    eggsConfig -> pseudohap = false;
    eggsConfig -> seqerr = 0;
    eggsConfig -> outFile = NULL;
    eggsConfig -> maskFile = NULL;
    eggsConfig -> betaMissing = NULL;
    eggsConfig -> randomMissing = NULL;
    eggsConfig -> meanMissing = -1;
    eggsConfig -> stdMissing = -1;
    eggsConfig -> length = -1;
    eggsConfig -> hap = false;
    eggsConfig -> deamin = NULL;
    eggsConfig -> probDeamination = 0;
    eggsConfig -> probTransition = 0;
    eggsConfig -> msOutput = false;
    eggsConfig -> stats = false;
    eggsConfig -> keep = false;
    eggsConfig -> help = false;
    eggsConfig -> command = NULL;
    eggsConfig -> seed = default_seed();

    // Get parameters from user.
    options = KETOPT_INIT;
    while ((c = ketopt(&options, argc, argv, 1, opt_str, long_options)) >= 0) {
        switch (c) {
            case 'e': eggsConfig -> eigenFiles = strdup(options.arg); break;
            case 'u': eggsConfig -> unphase = (int) strtol(options.arg, (char**) NULL, 10); break;
            case 'h': eggsConfig -> help = true; break;
            case 'p': eggsConfig -> unpolarize = (double) strtod(options.arg, (char**) NULL); break;
            case 's': eggsConfig -> pseudohap = true; break;
            case 'g': eggsConfig -> seqerr = (double) strtod(options.arg, (char**) NULL); break;
            case 'o': eggsConfig -> outFile = strdup(options.arg); break;
            case 'm': eggsConfig -> maskFile = strdup(options.arg); break;
            case 'b': eggsConfig -> betaMissing = strdup(options.arg); break;
            case 'r': eggsConfig -> randomMissing = strdup(options.arg); break;
            case 'l': eggsConfig -> length = (int) strtol(options.arg, (char**) NULL, 10); break;
            case 'a': eggsConfig -> hap = true; break;
            case 'd': eggsConfig -> deamin = strdup(options.arg); break;
            case 'x': eggsConfig -> msOutput = true; break;
            case 'k': eggsConfig -> keep = true; break;
            case 't': eggsConfig -> stats = true; break;
            case OPT_SEED:
                if (parse_seed(options.arg, &(eggsConfig -> seed)) != 0) {
                    fprintf(stderr, "--seed must be an integer in [0, 4294967295]. Exiting!\n");
                    destroy_eggs_configuration(eggsConfig);
                    return NULL;
                }
                break;
        }
	}
    
    // If a parameter was invalid, we return null.
    if (check_configuration(eggsConfig) != 0) {
        destroy_eggs_configuration(eggsConfig);
        return NULL;
    }

    // Copy user EGGS command.
    kstring_t* cmd = (kstring_t*) calloc(1, sizeof(kstring_t));
    for (int i = 0; i < argc; i++) 
        ksprintf(cmd, "%s ", argv[i]);
    eggsConfig -> command = cmd -> s;
    free(cmd);

    return eggsConfig;
}

void destroy_eggs_configuration(EggsConfig_t* eggsConfig) {
    if (eggsConfig == NULL)
        return;
    if (eggsConfig -> outFile != NULL)
        free(eggsConfig -> outFile);
    if (eggsConfig -> maskFile != NULL)
        free(eggsConfig -> maskFile);
    if (eggsConfig -> betaMissing != NULL)
        free(eggsConfig -> betaMissing);
    if (eggsConfig -> randomMissing != NULL)
        free(eggsConfig -> randomMissing);
    if (eggsConfig -> command != NULL)
        free(eggsConfig -> command);
    if (eggsConfig -> deamin != NULL)
        free(eggsConfig -> deamin);
    if (eggsConfig -> eigenFiles != NULL)
        free(eggsConfig -> eigenFiles);
    free(eggsConfig);
}