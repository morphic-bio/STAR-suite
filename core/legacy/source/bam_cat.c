/*

bam_cat -- efficiently concatenates bam files

bam_cat can be used to concatenate BAM files. Under special
circumstances, it can be used as an alternative to 'samtools merge' to
concatenate multiple sorted files into a single sorted file. For this
to work each file must be sorted, and the sorted files must be given
as command line arguments in order such that the final read in file i
is less than or equal to the first read in file i+1.

This code is derived from the bam_reheader function in samtools 0.1.8
and modified to perform concatenation by Chris Saunders on behalf of
Illumina.

2014-06-27: Alex Dobin modified the code slighlty:
* to compile with only htslib, no need for samtools package
* removed the samtools interface function (main)
* added header file "bam_cat.h"


########## License:

The MIT License

Original SAMtools work copyright (c) 2008-2009 Genome Research Ltd.
Modified SAMtools work copyright (c) 2010 Illumina, Inc.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.

*/

#include "bam_cat.h"

#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

#if defined(STAR_EXTERNAL_HTSLIB) && STAR_EXTERNAL_HTSLIB
#include <htslib/bgzf.h>
#include <htslib/sam.h>
#else
#include "htslib/htslib/bgzf.h"
#include "htslib/htslib/sam.h"
#endif
#include <cstring>

#define BUF_SIZE 0x10000

#define GZIPID1 31
#define GZIPID2 139

#define BGZF_EMPTY_BLOCK_SIZE 28


int bam_cat(int nfn, char * const *fn, const bam_hdr_t *h, const char* outbam)
{
    BGZF *fp;
    uint8_t *buf = NULL;
    uint8_t ebuf[BGZF_EMPTY_BLOCK_SIZE];
    const int es=BGZF_EMPTY_BLOCK_SIZE;
    int i;

    fp = strcmp(outbam, "-")? bgzf_open(outbam, "w") : bgzf_fdopen(fileno(stdout), "w");
    if (fp == 0) {
        fprintf(stderr, "[%s] ERROR: fail to open output file '%s'.\n", __func__, outbam);
        return 1;
    }
    int result = -1;
    BGZF *in = NULL;
    bam_hdr_t *old = NULL;
    if (h && bam_hdr_write(fp, h) != 0) goto cleanup;

    buf = (uint8_t*) malloc(BUF_SIZE);
    if (!buf) goto cleanup;
    for(i = 0; i < nfn; ++i){
        int len,j;

        in = strcmp(fn[i], "-")? bgzf_open(fn[i], "r") : bgzf_fdopen(fileno(stdin), "r");
        if (in == 0) {
            fprintf(stderr, "[%s] ERROR: fail to open file '%s'.\n", __func__, fn[i]);
            goto cleanup;
        }
        if (in->is_write) goto cleanup;

        old = bam_hdr_read(in);
        if (!old || (h == 0 && i == 0 && bam_hdr_write(fp, old) != 0)) goto cleanup;

        if (in->block_offset < in->block_length) {
            const int remaining = in->block_length - in->block_offset;
            if (bgzf_write(fp, (char*)in->uncompressed_block + in->block_offset, remaining) != remaining ||
                bgzf_flush(fp) != 0) goto cleanup;
        }

        j=0;
        while ((len = bgzf_raw_read(in, buf, BUF_SIZE)) > 0) {
            if(len<es){
                int diff=es-len;
                if(j==0) {
                    fprintf(stderr, "[%s] ERROR: truncated file?: '%s'.\n", __func__, fn[i]);
                    goto cleanup;
                }
                if (bgzf_raw_write(fp, ebuf, len) != len) goto cleanup;
                memmove(ebuf,ebuf+len,diff);
                memcpy(ebuf+diff,buf,len);
            } else {
                if (j && bgzf_raw_write(fp, ebuf, es) != es) goto cleanup;
                len-= es;
                memcpy(ebuf,buf+len,es);
                if (bgzf_raw_write(fp, buf, len) != len) goto cleanup;
            }
            j=1;
        }

        if (len < 0 || !j) goto cleanup;
        /* check final gzip block */
        {
            const uint8_t gzip1=ebuf[0];
            const uint8_t gzip2=ebuf[1];
            uint32_t isize;
            memcpy(&isize, ebuf+es-4, sizeof(isize));
            if(((gzip1!=GZIPID1) || (gzip2!=GZIPID2)) || (isize!=0)) {
                fprintf(stderr, "[%s] WARNING: Unexpected block structure in file '%s'.", __func__, fn[i]);
                fprintf(stderr, " Possible output corruption.\n");
                if (bgzf_raw_write(fp, ebuf, es) != es) goto cleanup;
            }
        }
        bam_hdr_destroy(old);
        old = NULL;
        int status = bgzf_close(in);
        in = NULL;
        if (status != 0) goto cleanup;
    }
    result = 0;
cleanup:
    if (old) bam_hdr_destroy(old);
    if (in && bgzf_close(in) != 0) result = -1;
    free(buf);
    if (bgzf_close(fp) != 0) result = -1;
    return result;
}
