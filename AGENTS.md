# AGENTS.md

Guidance for coding agents working in the `minipan` repository.

## Project Overview

`minipan` is a C99 library (`libminipan.a`) and CLI (`minipan`) implementing a locally consistent, strand-symmetric hierarchical grammar for compressing and indexing collections of nucleotide sequences into compact binary archives with fast random-access subsequence extraction, pan-genome phrase analysis, and mapping index construction:
- **Compressed grammar (`.mpz`, magic `MPZ\1`, default output)**: block-compressed zstd arrays (`mp_zgram_t`) with per-block checksums, parallel conversion to/from `mp_raw_t`, streaming auto-detection via `mp_read()`/`mp_read_core()`, and lazy block-cached subsequence extraction.
- **Raw grammar (`.mpr`, magic `MPR\1`)**: bit-packed integer arrays (`mp_raw_t`) for fast in-memory access, merging, counting, and mapping index construction.
- **Mapping index (`.mpm`, magic `MPM\1`)**: contracted upward-only DAG (`mp_midx_t`) eliminating `in_deg == 1` and short (`< min_len`) phrases, paired with a radix-bucketed 64-bit hash table over the seed frontier for read mapping and chaining.

Currently only the 5-symbol nucleotide alphabet (`MP_AT_NT`: `A=0, C=1, G=2, T=3, N=4`) is implemented across parsing, merging, and extraction.

## Build and Verification

- **Build**: `make` (builds `libminipan.a` and `minipan` with `-std=c99 -g -Wall -O3`, bundled `mimalloc` and `minigz`, and `-lzstd`).
- **Build against a compiled zstd directory or install prefix**: `make zstd=/path/to/zstd` (adds `-I$(zstd)/include -I$(zstd)/lib` and links `$(zstd)/lib/libzstd.a` statically).
- **Build without mimalloc**: `make mimalloc=0`
- **Build with ASan**: `make asan=1 mimalloc=0` (use `mimalloc=0` with ASan to avoid allocator interposition conflicts).
- **Clean**: `make clean`
- **Update Makefile dependencies**: `make depend`

There is currently no automated test suite. Verify changes by building cleanly (`make`) and running CLI round-trip checks:
- Build single-threaded (`./minipan build -t 1 -o a.mpz in.fa`) and multi-threaded (`./minipan build -t 4 -o b.mpz in.fa`), plus raw output (`-O r -o b.mpr`).
- Normalize and convert archives (`./minipan convert -n -O z -o a.norm.mpz a.mpz`, `./minipan convert -t 4 -o b.mpr b.mpz`, including streaming via `-`), and verify `./minipan extract` reproduces identical FASTA sequences on both `.mpr` and `.mpz` (forward and reverse-complement regions, and with `-m`).
- Test incremental build (`-i` with `.mpr` or `.mpz`), `./minipan merge` (outputs `.mpr` by default, `-z` for `.mpz`), `./minipan mapidx -t 4 a.mpz` (creates `a.mpz.mpm`, or `-o FILE`), `./minipan stat -t 4`, and `./minipan uniq -t 4`.

`tex/notes.tex`, `tex/Makefile`, `tex/toy-example.py`, and `tex/toy-strand.py` are tracked documentation/illustration files and are not part of the C build. Ignore untracked files in `tex/` (drafts, generated `tex/toy-*.tex`, and LaTeX build artifacts such as `*.pdf`, `*.aux`, `*.log`) and the untracked `tmp/` directory.

## Architecture and Source Files

### Public & Private Headers
- `minipan.h` — Public C API (`mp_alphabet_t`, `mp_fmt_t`, `mp_strhead_t`, `mp_bopt_t`, `mp_zopt_t`, `mp_iopt_t`, `mp_build_t`, `mp_raw_t`, `mp_bopt_init`, `mp_zopt_init`, `mp_iopt_init`, `mp_read_core`, `mp_read`, `mp_raw_read`/`write`, `mp_raw_label2idx`, `mp_raw_strlen`, `mp_raw_extract_nt`, `mp_build_merge`, `mp_norm`).
- `zgram.h` — Public C API for block-compressed zstd grammar (`mp_zenc_t`, `mp_zarr_t`, `mp_lvlz_t`, `mp_zgram_t`, `mp_zgram_buf_t`, `mp_zg_from_raw`, `mp_raw_from_zg`, `mp_zgram_destroy`, `mp_zgram_read`/`write`, `mp_zgram_buf_init`/`destroy`, `mp_zgram_extract_nt`, `mp_zgram_len`, `mp_zgram_label2idx`).
- `mppriv.h` — Internal constants (`MP_DEFAULT_THREAD = 4`), structs (`mp_lvlb_t`, `mp_lvlr_t`, `mp_raw_t`, `mp_build_t`, `mp_pn_buf_t`, `mp_put_t`, `mp_set_t`, `mp_phrase_t`, `mp_phrase_set_t`, `mp_seed_t`, `mp_midx_t`), inline helpers (`mp_raw_len`, `mp_pn_comp0`, `mp_pack_edge`, `mp_hash64`, `mp_put_prep`, `mp_ceil_log2_u64`), and internal declarations (`mp_midx_*`, `mp_label_split`, etc.).

### Core Implementation
- `main.c` — CLI entry point and subcommands: `build` (`b`), `mapidx` (with `-t`, `-l`, `-o`; defaults to `<in>.mpm`, requires `-o` for stdin `-`), `merge` (`m`, outputs `.mpr` unless `-z` is given), `convert` (with `-n` for re-normalization and `-O z|r`), `stat` (`s`), `extract` (`e`, with `-m NUM` cache budget), `uniq` (with `-l`, `-L`, `-f`, `-t`), `version`. `extract` and `convert` dispatch `.mpr`/`.mpz` via `mp_read_core()`; `merge`/`convert`/`stat`/`uniq`/`mapidx` accept `-t` (defaulting to `MP_DEFAULT_THREAD = 4`).
- `option.c` — Default `mp_bopt_t` (`n_thread = MP_DEFAULT_THREAD = 4`, `at = MP_AT_NT`, `fmt = MP_FMT_MPZ`, `batch_size = 4e9`), `mp_zopt_t` (`zstd_lvl = 3`, `blk_sz = 16384`), and `mp_iopt_t` (`min_len = 31`, `max_len = 1024`) initialization.
- `parse.c` — Level-0 symbol fingerprint generation (`mp_gen_fp0` via `XXH3_64bits`) and batched two-tier hash lookup/insert with prefetching (`mp_put_batch`).
- `parse-nt.c` — Locally consistent, strand-canonical multi-level parser (`mp_pn_parse`, `mp_pn_parse0`, `mp_pn_parse0_batch` with short-phrase cache, `mp_pn_parse1`, `mp_pn_parse1_batch`, `mp_pn_phrase0`, `mp_pn_phrase1`, non-static `mp_pn_strand0`). `mp_pn_parse()` runs `mp_pn_parse0_batch()` followed by `mp_pn_parse1_batch()` at higher levels, cutting phrases at strict local minima of adjacent gap hashes (`h[1] < h[0] && h[1] < h[2]`), canonicalizing each phrase against its reverse complement (comparing fingerprints across the full phrase `j < len` in `mp_pn_strand1`/`mp_pn_strand1_fp`), deduplicating into `htb_map_t`, and generating forward/reverse 32-bit fingerprints (`mp_fp_t`).
- `build.c` — `mp_build_t` lifecycle (`mp_build_init`, `mp_build_destroy`), label append (`mp_build_add_label`), and label reordering (`mp_build_reorder_label`).
- `buildcli.c` — FASTA/FASTQ reader (`kseq.h` backed by bundled `minigz.h`, multi-file) and `main_build` (outputs `.mpz` by default, `-O r` for `.mpr`, `-i` for incremental build via `mp_read()`, `-K` for batch size). Single-threaded mode parses directly into `b0`. Multi-threaded mode runs a 2-stage `kt_pipeline` + `kt_for` (aborting on duplicate sequence labels): workers parse into thread-local `mp_build_t` with read-only pointers (`h0`, `f0`) to the frozen global grammar, then merge into `b0` via `mp_build_mergeb_batch`, reorder labels to input order, and convert/normalize via `mp_raw_from_build(b, 1)`.
- `rawgram.c` — Conversion `mp_raw_from_build(b, norm)`, phrase length inference (`mp_raw_infer_len` for levels `2+`), recursive subsequence extraction (`mp_raw_extract_nt`, `mp_raw_extract_nt_core`), `mp_raw_strlen`, label hash indexing (`mp_strmap_*`, keeping first index on duplicates), and `mp_raw_reorder_label`.
- `zgram.c` — Block-compressed zstd grammar codecs (`RAW_U8`, `OFF_DVAR`, `LEN_BSHUF`, `A_VAR`, `A_4REG`) with `ZSTD_c_checksumFlag = 1` via `ZSTD_compress2()`, `kt_for`-parallel `mp_zg_from_raw()` / `mp_raw_from_zg()`, error propagation on corrupted blocks, `mp_zgram_t` lifecycle, and lazy extraction (`mp_zgram_extract_nt`, `mp_zgram_len`) backed by `mp_zgram_buf_t` (archive-bound `mp_zgram_buf_init(z, max_mem)` with direct per-array block pointer tables and Clock second-chance eviction with buffer reuse; `max_mem == 0` auto-scales as `clamp(2 * compressed_size, 1 GB, 16 GB)`).
- `mapidx.c` — Mapping index construction (`mp_midx_index`, `mp_midx_destroy`): top-down grammar contraction skipping `in_deg == 1` and `< min_len` phrases to build CSR upward edges (`up`, `off`, `lvl_off`), bottom-up recursive 64-bit canonical hashing (`XXH3_64bits` + `mp_hash64`) of the seed frontier (`min_len <= len <= max_len` at level 1 or with any child `< min_len`), and radix-bucketed seed collation (`seed`, `seed_idx`) using `ksort.h`, plus copying `labels`, `str_label`, and `str_len`.
- `count.c` — Top-down phrase occurrence counting (`mp_count`), parallel counting of phrases unique in each string set (`mp_count_uniq` with 64-bit word-level 2-bit bitmask merging), and parallel extraction of conserved unique phrases (`mp_uniq_seq`, filtering out phrases that have a child of length `>= min_len` with count `>=` the parent's count).
- `merge.c` — Merging `mp_raw_t` into `mp_build_t` (`mp_build_merge`, `mp_build_from_raw`) and merging worker `mp_build_t` into global `mp_build_t` (`mp_build_mergeb_batch`).
- `norm.c` — Deterministic canonical phrase ID renumbering via depth-first traversal from sequence heads (`mp_norm`), making phrase IDs independent of thread/batch ordering.
- `format.c` — Binary archive I/O for `.mpr` (`MP_RAW_MAGIC = "MPR\1"`), `.mpz` (`MP_ZGRAM_MAGIC = "MPZ\1"`), and `.mpm` (`MP_MIDX_MAGIC = "MPM\1"`): shared header/strhead helpers (`mp_write_hdr`, `mp_read_head`), 8-byte aligned layouts (64-byte header for `.mpm`), header/table validation, `ferror`/`fflush`/`fclose` write error checks, streaming-safe magic dispatch (`mp_read_core`, `mp_read`), and format-specific readers/writers (`mp_raw_read`/`write`, `mp_zgram_read`/`write`, `mp_midx_read`/`write`).
- `misc.c` — Genomic region string parser (`mp_raw_parse_reg`, `mp_zgram_parse_reg`: `label`, `label:st-en` 1-based inclusive; `st > en` requests reverse complement), PanSN `#`-delimited string-set grouping (`mp_set_init`, `mp_set_destroy`), and NUL-separated label pointer splitting (`mp_label_split`).

### Documentation
- `tex/notes.tex` — LaTeX algorithm notes formalizing locally consistent grammar construction for ordinary and strand-symmetric nucleotide strings (gap hash, palindrome fingerprint invariant, canonical phrase construction) and grammar properties/seed-based read chaining (§3).
- `tex/Makefile`, `tex/toy-example.py`, `tex/toy-strand.py` — Build rules and generators for worked TikZ grammar examples included in `tex/notes.tex`.

### Data Structures & Vendored Utilities
- `bytesmap.h` / `bytesmap.c` — Sharded open-addressing byte-blob hash table (`htb_map_t`) backed by a chunked arena (`htb_chunk_t`, `htb_chunk_alloc`, `htb_chunk_alloc_offset`) with prefetch helpers (`htb_prefetch_bucket`, `htb_prefetch_blob_ptr`). Each arena record stores `[uint32_t id][uint32_t len][blob bytes]`.
- `bpa.h` — Bit-packed integer array (`bpa_t`), including prefetch (`bpa_prefetch`) and power-of-2 no-split helpers (`bpa_ns_get`, saturating `bpa_ns_inc`, `bpa_ns_add`).
- `minigz.h` / `minigz.c` — Bundled lightweight gzip/plain-file reader replacing system `zlib` in `buildcli.c`.
- `kommon.h` / `kommon.c`, `kthread.h` / `kthread.c`, `khashl.h`, `ksort.h`, `kseq.h`, `ketopt.h`, `xxh-lite.h`, `mimalloc/` — Shared klib-style utilities, XXH3, and vendored mimalloc. Avoid modifying vendored headers/mimalloc unless specifically needed.

## Key Invariants and Bit Layouts

- **Sequence head (`mp_strhead_t::head`, `uint64_t`)**:
  - `head & 0xff`: top grammar level `lvl` (`1 <= lvl < MP_LVL_MAX = 64`).
  - `(head >> 8) & 1`: strand (`0` = forward, `1` = reverse complement).
  - `head >> 9`: phrase ID at level `lvl` (`head >> 8` is the signed ID `id << 1 | strand`).
- **Level 1+ symbol encoding (`mp_id_t`, `uint32_t`)**:
  - Encoded as `id << 1 | strand`.
  - Fingerprints (`mp_fp_t`, `uint32_t`) are stored in pairs: `f[2*id]` (forward) and `f[2*id + 1]` (reverse complement). For palindromic phrases, `f[2*id] == f[2*id + 1]`; for non-palindromes, they are guaranteed distinct. `mp_pn_comp1()` relies on `f[0] == f[1]` to keep palindromic symbols unchanged and flip non-palindromes (`a ^ 1`).
- **Level 0 nucleotide encoding (`MP_AT_NT`)**:
  - `A=0, C=1, G=2, T=3, N=4` via `kom_nt4_table`. Complement is `mp_pn_comp0(a)` (`3 - a` for `a < 4`, unchanged for `N`).
- **Level 1 `len[]` omitted in both `.mpr` and `.mpz`**:
  - `lvl[1].len` is always empty (`sz == 0, b == 0, a == NULL` in `mp_raw_t`; `n_blk == 0` in `mp_zgram_t`) since `len[id] == off[id+1] - off[id]`. Always use `mp_raw_len(d, l, id)` (or `mp_raw_strlen(d, str_idx)`) rather than indexing `d->lvl[l].len` directly when `l` may be `1`. `mp_raw_read_body()` skips/discards `lvl[1].len` from legacy `.mpr` files for backward compatibility.
- **Two-tier tables during multi-threaded parsing (`mp_lvlb_t`)**:
  - `h0` / `f0` point to the frozen global grammar from prior batches and must be treated as read-only by workers.
  - `h1` / `f1` hold newly inserted phrases; local phrase IDs are offset by `n0 = h0 ? h0->count : 0` during parsing and remapped in `mp_build_mergeb_batch()`.
- **MPZ block layout (`mp_zarr_t`)**:
  - `blk_sz` must be a power of 2 and `>= 64` so parallel decompression in `mp_raw_from_zg()` writes to disjoint 64-bit word ranges of `bpa_t::a[]` without locking.
  - Every `MP_ZENC_OFF_DVAR` block stores `[uint64_t base_off][ne LEB128 deltas]` so `off[id]` and `off[id+1]` are both available within a single block; `mp_raw_from_zg()` writes the final `off[n_phrase] = a.n_elem` after parallel decompression.
  - Blocks are compressed with `ZSTD_compress2()` + `ZSTD_c_checksumFlag = 1` so decompression catches bit-level corruption and returns errors cleanly without relying on `assert()`.
- **Mapping index (`.mpm` / `mp_midx_t`)**:
  - Contracted branch nodes (`in_deg >= 2` and `len >= min_len`) are numbered densely in ascending grammar level order across `lvl_off[0..n_lvl]`, with `n_node = lvl_off[n_lvl]`. Sequence heads are represented by virtual root target IDs `n_node + str_id` (`0 <= str_id < n_str`), so every upward edge strictly increases node ID (`target_id > source_id`, valid topological order).
  - Packed 64-bit upward edges and seed anchors use `mp_pack_edge(id_shift, target_id, off5, rev) = (target_id << id_shift) | (off5 << 1) | rev`, where `id_shift = 64 - max(1, ceil_log2(n_node + n_str))` and `off5` is the 5'-end coordinate of the child in the target (`start` when `rev == 0`, `end = start + len` when `rev == 1`). Composing two edges preserves 5'-end coordinates without storing phrase lengths (`off_new = parent_off + child_off` if `parent_rev == 0`, else `parent_off - child_off`).
  - Bottom-up recursive 64-bit seed hashing (`mp_midx_index_seed`) requires no `is_pal[]` array because palindromic children always have strand bit `0` in `mp_raw_t`.
  - Seed lookup splits 64-bit hashes into a `seed_pre`-bit radix bucket (`seed_idx[bucket] = start << 32 | count`, `8 <= seed_pre <= 26`) and a 32-bit key `mp_seed_t::h32 = (uint32_t)(h64 >> (64 - seed_pre - 32))` sorted ascending within each bucket; `(hi, lo)` reconstructs the 64-bit packed anchor `(uint64_t)hi << 32 | lo`.
- **Ownership, threading, and lifecycle traps**:
  - `mp_raw_from_build(b, norm)` destroys and frees `b`.
  - `mp_build_mergeb_batch(b_dst, b_src, n0)` destroys and frees `b_src` (freeing `h1`/`f1` only, never `h0`/`f0`).
  - `mp_midx_index(io, r, free_raw)` destroys and frees `r` (including releasing `r->lvl[]` early during construction) when `free_raw != 0`.
  - `mp_norm(d)` reorders `lvl[].off` and `lvl[].a` without updating `lvl[].len` — callers **must** call `mp_raw_infer_len(d)` after `mp_norm(d)`.
  - `bpa_init()` zeroes `bpa_t` without freeing an existing `b->a`, `bpa_set0()` uses bitwise OR assuming zero-initialized storage, and `bpa_ns_*()` requires `bit` to be a power of 2 in `[1, 64]`.
  - `kt_for()` uses dynamic work stealing: worker outputs must be indexed by item index `i` (not `tid`), and parallel writes to bit-packed `bpa_t` arrays must partition on 64-bit word boundaries.
  - Never hold a decoded block pointer from `zg_get_blk()` across another `zg_get_blk()` call, as Clock cache eviction may reuse or free it.
  - Each `mp_zgram_buf_t` is bound to a single `mp_zgram_t` passed to `mp_zgram_buf_init(z, max_mem)` and must not be reused across different archives.

## Coding Conventions

- Keep code C99-compliant (`-std=c99 -Wall`) with no external dependencies beyond `-lpthread -lzstd -lm`.
- Follow the existing klib/Heng Li style: tabs for indentation, short focused functions, prefix namespaces (`mp_`, `mp_pn_`, `mp_raw_`, `mp_zgram_`, `mp_zg_`, `mp_midx_`, `mp_build_`, `mp_set_`, `htb_`, `bpa_`, `kom_`), and `kom_malloc`/`kom_calloc`/`kom_realloc`/`kom_grow` macros from `kommon.h`.
- Preserve exact determinism: `mp_pn_parse0_batch()` and `mp_pn_parse1_batch()` must assign the exact same phrase IDs as sequential `mp_pn_parse0()` and `mp_pn_parse1()`, multi-threaded `build` (which normalizes) must produce the same normalized grammar as single-threaded `build` followed by `norm`, and `.mpr` <-> `.mpz` conversion must round-trip losslessly.
