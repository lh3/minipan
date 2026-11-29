#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "minipan.h"
#include "kommon.h"
#include "ketopt.h"

int main_build(int argc, char *argv[]);
int main_build0(int argc, char *argv[]);
int main_extract(int argc, char *argv[]);

static int usage(FILE *fp, int is_long)
{
	fprintf(fp, "Usage: minipan <command> <arguments>\n");
	fprintf(fp, "Commands:\n");
	fprintf(fp, "  build0     build archive on a single thread (for testing)\n");
	fprintf(fp, "  build      build archive (not implemented)\n");
	fprintf(fp, "  extract    extract a subsequence\n");
	fprintf(fp, "  version    print the version number\n");
	return fp == stdout? 0 : 1;
}

int main(int argc, char *argv[])
{
	int ret = 0;
	kom_realtime();
	if (argc == 1) return usage(stdout, 0);
	else if (strcmp(argv[1], "build") == 0) ret = main_build(argc-1, argv+1);
	else if (strcmp(argv[1], "build0") == 0) ret = main_build0(argc-1, argv+1);
	else if (strcmp(argv[1], "extract") == 0 || strcmp(argv[1], "e") == 0) ret = main_extract(argc-1, argv+1);
	else if (strcmp(argv[1], "version") == 0) {
		printf("%s\n", MP_VERSION);
		return 0;
	} else {
		fprintf(stderr, "ERROR: unknown command '%s'\n", argv[1]);
		return 1;
	}

	if (kom_verbose >= 3 && argc > 2 && ret == 0) {
		int i;
		fprintf(stderr, "[M::%s] Version: %s\n", __func__, MP_VERSION);
		fprintf(stderr, "[M::%s] CMD:", __func__);
		for (i = 0; i < argc; ++i)
			fprintf(stderr, " %s", argv[i]);
		fprintf(stderr, "\n[M::%s] Real time: %.3f sec; CPU: %.3f sec; Peak RSS: %.3f GB\n", __func__, kom_realtime(), kom_cputime(), kom_peakrss() / 1024.0 / 1024.0 / 1024.0);
	}
	return ret;
}

int main_extract(int argc, char *argv[])
{
	return 0;
}
