CC=			gcc
CFLAGS=		-std=c99 -g -Wall -O3
CPPFLAGS=
LDFLAGS=
INCLUDES=
LOBJS=		kommon.o kthread.o bytesmap.o parse.o parse-dna.o build.o
AOBJS=
MALLOC_O=	mimalloc.o
PROG=		minipan
LIBS=		-lpthread -lz -lm

ifneq ($(asan),)
	override CFLAGS+=-fsanitize=address
	override LDFLAGS+=-fsanitize=address
	override LIBS+=-ldl
endif

ifeq ($(mimalloc),0)
	MALLOC_O=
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
		$(CC) $(CFLAGS) $(LDFLAGS) $(MALLOC_O) $(AOBJS) main.o -o $@ -L. -lminipan $(LIBS)

clean:
		rm -fr *.o a.out $(PROG) *~ *.a *.dSYM

depend:
		(LC_ALL=C; export LC_ALL; makedepend -Y -- $(CFLAGS) $(DFLAGS) -- *.c *.cpp)

# DO NOT DELETE

build.o: mppriv.h minipan.h ketopt.h
bytesmap.o: bytesmap.h kommon.h
kommon.o: kommon.h
kthread.o: kthread.h
main.o: minipan.h kommon.h
parse-dna.o: mppriv.h minipan.h bytesmap.h xxh-lite.h
parse.o: mppriv.h minipan.h xxh-lite.h
