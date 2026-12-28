CC=			gcc
CFLAGS=		-std=c99 -g -Wall -O3
CPPFLAGS=
LDFLAGS=
INCLUDES=
LOBJS=		kommon.o kthread.o bytesmap.o option.o parse.o parse-nt.o rawgram.o format.o zgram.o misc.o \
			merge.o norm.o build.o count.o upidx.o mapalgo.o lchain.o
AOBJS=		minigz.o buildcli.o mapcli.o
MALLOC_O=	mimalloc.o
LIBZSTD=	-lzstd
PROG=		minipan
LIBS=		-lpthread -lm

ifneq ($(asan),)
	override CFLAGS+=-fsanitize=address
	override LDFLAGS+=-fsanitize=address
	override LIBS+=-ldl
endif

ifeq ($(mimalloc),0)
	MALLOC_O=
endif

ifneq ($(zstd),)
	override INCLUDES+=-I$(zstd)/include -I$(zstd)/lib
	override LIBZSTD=$(zstd)/lib/libzstd.a
endif

.SUFFIXES:.c .o
.PHONY:all clean depend

.c.o:
		$(CC) -c $(CFLAGS) $(CPPFLAGS) $(INCLUDES) $< -o $@

all:$(PROG)

mimalloc.o:
		$(CC) -c -std=gnu11 -O3 -Wall -Wextra -DNDEBUG -DMI_MALLOC_OVERRIDE -DMI_OSX_INTERPOSE=1 -DMI_OSX_ZONE=1 -Imimalloc mimalloc/static.c -o $@

libminipan.a:$(LOBJS)
		$(AR) -csru $@ $(LOBJS)

minipan:libminipan.a $(MALLOC_O) $(AOBJS) main.o
		$(CC) $(CFLAGS) $(LDFLAGS) $(MALLOC_O) $(AOBJS) main.o -o $@ -L. -lminipan $(LIBZSTD) $(LIBS)

clean:
		rm -fr *.o a.out $(PROG) *~ *.a *.dSYM

depend:
		(LC_ALL=C; export LC_ALL; makedepend -Y -- $(CFLAGS) $(DFLAGS) -- *.c *.cpp)

# DO NOT DELETE

build.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h kommon.h
buildcli.o: minigz.h mppriv.h minipan.h zgram.h bytesmap.h bpa.h kommon.h
buildcli.o: ketopt.h kthread.h kseq.h
bytesmap.o: bytesmap.h kommon.h
count.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h kommon.h kthread.h
format.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h kommon.h
kommon.o: kommon.h
kthread.o: kthread.h
lchain.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h kommon.h
main.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h kommon.h ketopt.h
mapalgo.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h kommon.h ksort.h
mapcli.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h ketopt.h kthread.h
mapcli.o: kseq.h kommon.h minigz.h
merge.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h kommon.h xxh-lite.h
minigz.o: minigz.h
misc.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h kommon.h
norm.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h kommon.h
option.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h
parse-nt.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h kommon.h xxh-lite.h
parse.o: kommon.h mppriv.h minipan.h zgram.h bytesmap.h bpa.h xxh-lite.h
rawgram.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h kommon.h khashl.h
upidx.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h kommon.h xxh-lite.h
upidx.o: ksort.h
zgram.o: mppriv.h minipan.h zgram.h bytesmap.h bpa.h kommon.h kthread.h
