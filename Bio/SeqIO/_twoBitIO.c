#define PY_SSIZE_T_CLEAN
#include "Python.h"


static const char bases[][4] = {{'T', 'T', 'T', 'T'},  /* 00 00 00 00 */
                                {'T', 'T', 'T', 'C'},  /* 00 00 00 01 */
                                {'T', 'T', 'T', 'A'},  /* 00 00 00 10 */
                                {'T', 'T', 'T', 'G'},  /* 00 00 00 11 */
                                {'T', 'T', 'C', 'T'},  /* 00 00 01 00 */
                                {'T', 'T', 'C', 'C'},  /* 00 00 01 01 */
                                {'T', 'T', 'C', 'A'},  /* 00 00 01 10 */
                                {'T', 'T', 'C', 'G'},  /* 00 00 01 11 */
                                {'T', 'T', 'A', 'T'},  /* 00 00 10 00 */
                                {'T', 'T', 'A', 'C'},  /* 00 00 10 01 */
                                {'T', 'T', 'A', 'A'},  /* 00 00 10 10 */
                                {'T', 'T', 'A', 'G'},  /* 00 00 10 11 */
                                {'T', 'T', 'G', 'T'},  /* 00 00 11 00 */
                                {'T', 'T', 'G', 'C'},  /* 00 00 11 01 */
                                {'T', 'T', 'G', 'A'},  /* 00 00 11 10 */
                                {'T', 'T', 'G', 'G'},  /* 00 00 11 11 */
                                {'T', 'C', 'T', 'T'},  /* 00 01 00 00 */
                                {'T', 'C', 'T', 'C'},  /* 00 01 00 01 */
                                {'T', 'C', 'T', 'A'},  /* 00 01 00 10 */
                                {'T', 'C', 'T', 'G'},  /* 00 01 00 11 */
                                {'T', 'C', 'C', 'T'},  /* 00 01 01 00 */
                                {'T', 'C', 'C', 'C'},  /* 00 01 01 01 */
                                {'T', 'C', 'C', 'A'},  /* 00 01 01 10 */
                                {'T', 'C', 'C', 'G'},  /* 00 01 01 11 */
                                {'T', 'C', 'A', 'T'},  /* 00 01 10 00 */
                                {'T', 'C', 'A', 'C'},  /* 00 01 10 01 */
                                {'T', 'C', 'A', 'A'},  /* 00 01 10 10 */
                                {'T', 'C', 'A', 'G'},  /* 00 01 10 11 */
                                {'T', 'C', 'G', 'T'},  /* 00 01 11 00 */
                                {'T', 'C', 'G', 'C'},  /* 00 01 11 01 */
                                {'T', 'C', 'G', 'A'},  /* 00 01 11 10 */
                                {'T', 'C', 'G', 'G'},  /* 00 01 11 11 */
                                {'T', 'A', 'T', 'T'},  /* 00 10 00 00 */
                                {'T', 'A', 'T', 'C'},  /* 00 10 00 01 */
                                {'T', 'A', 'T', 'A'},  /* 00 10 00 10 */
                                {'T', 'A', 'T', 'G'},  /* 00 10 00 11 */
                                {'T', 'A', 'C', 'T'},  /* 00 10 01 00 */
                                {'T', 'A', 'C', 'C'},  /* 00 10 01 01 */
                                {'T', 'A', 'C', 'A'},  /* 00 10 01 10 */
                                {'T', 'A', 'C', 'G'},  /* 00 10 01 11 */
                                {'T', 'A', 'A', 'T'},  /* 00 10 10 00 */
                                {'T', 'A', 'A', 'C'},  /* 00 10 10 01 */
                                {'T', 'A', 'A', 'A'},  /* 00 10 10 10 */
                                {'T', 'A', 'A', 'G'},  /* 00 10 10 11 */
                                {'T', 'A', 'G', 'T'},  /* 00 10 11 00 */
                                {'T', 'A', 'G', 'C'},  /* 00 10 11 01 */
                                {'T', 'A', 'G', 'A'},  /* 00 10 11 10 */
                                {'T', 'A', 'G', 'G'},  /* 00 10 11 11 */
                                {'T', 'G', 'T', 'T'},  /* 00 11 00 00 */
                                {'T', 'G', 'T', 'C'},  /* 00 11 00 01 */
                                {'T', 'G', 'T', 'A'},  /* 00 11 00 10 */
                                {'T', 'G', 'T', 'G'},  /* 00 11 00 11 */
                                {'T', 'G', 'C', 'T'},  /* 00 11 01 00 */
                                {'T', 'G', 'C', 'C'},  /* 00 11 01 01 */
                                {'T', 'G', 'C', 'A'},  /* 00 11 01 10 */
                                {'T', 'G', 'C', 'G'},  /* 00 11 01 11 */
                                {'T', 'G', 'A', 'T'},  /* 00 11 10 00 */
                                {'T', 'G', 'A', 'C'},  /* 00 11 10 01 */
                                {'T', 'G', 'A', 'A'},  /* 00 11 10 10 */
                                {'T', 'G', 'A', 'G'},  /* 00 11 10 11 */
                                {'T', 'G', 'G', 'T'},  /* 00 11 11 00 */
                                {'T', 'G', 'G', 'C'},  /* 00 11 11 01 */
                                {'T', 'G', 'G', 'A'},  /* 00 11 11 10 */
                                {'T', 'G', 'G', 'G'},  /* 00 11 11 11 */
                                {'C', 'T', 'T', 'T'},  /* 01 00 00 00 */
                                {'C', 'T', 'T', 'C'},  /* 01 00 00 01 */
                                {'C', 'T', 'T', 'A'},  /* 01 00 00 10 */
                                {'C', 'T', 'T', 'G'},  /* 01 00 00 11 */
                                {'C', 'T', 'C', 'T'},  /* 01 00 01 00 */
                                {'C', 'T', 'C', 'C'},  /* 01 00 01 01 */
                                {'C', 'T', 'C', 'A'},  /* 01 00 01 10 */
                                {'C', 'T', 'C', 'G'},  /* 01 00 01 11 */
                                {'C', 'T', 'A', 'T'},  /* 01 00 10 00 */
                                {'C', 'T', 'A', 'C'},  /* 01 00 10 01 */
                                {'C', 'T', 'A', 'A'},  /* 01 00 10 10 */
                                {'C', 'T', 'A', 'G'},  /* 01 00 10 11 */
                                {'C', 'T', 'G', 'T'},  /* 01 00 11 00 */
                                {'C', 'T', 'G', 'C'},  /* 01 00 11 01 */
                                {'C', 'T', 'G', 'A'},  /* 01 00 11 10 */
                                {'C', 'T', 'G', 'G'},  /* 01 00 11 11 */
                                {'C', 'C', 'T', 'T'},  /* 01 01 00 00 */
                                {'C', 'C', 'T', 'C'},  /* 01 01 00 01 */
                                {'C', 'C', 'T', 'A'},  /* 01 01 00 10 */
                                {'C', 'C', 'T', 'G'},  /* 01 01 00 11 */
                                {'C', 'C', 'C', 'T'},  /* 01 01 01 00 */
                                {'C', 'C', 'C', 'C'},  /* 01 01 01 01 */
                                {'C', 'C', 'C', 'A'},  /* 01 01 01 10 */
                                {'C', 'C', 'C', 'G'},  /* 01 01 01 11 */
                                {'C', 'C', 'A', 'T'},  /* 01 01 10 00 */
                                {'C', 'C', 'A', 'C'},  /* 01 01 10 01 */
                                {'C', 'C', 'A', 'A'},  /* 01 01 10 10 */
                                {'C', 'C', 'A', 'G'},  /* 01 01 10 11 */
                                {'C', 'C', 'G', 'T'},  /* 01 01 11 00 */
                                {'C', 'C', 'G', 'C'},  /* 01 01 11 01 */
                                {'C', 'C', 'G', 'A'},  /* 01 01 11 10 */
                                {'C', 'C', 'G', 'G'},  /* 01 01 11 11 */
                                {'C', 'A', 'T', 'T'},  /* 01 10 00 00 */
                                {'C', 'A', 'T', 'C'},  /* 01 10 00 01 */
                                {'C', 'A', 'T', 'A'},  /* 01 10 00 10 */
                                {'C', 'A', 'T', 'G'},  /* 01 10 00 11 */
                                {'C', 'A', 'C', 'T'},  /* 01 10 01 00 */
                                {'C', 'A', 'C', 'C'},  /* 01 10 01 01 */
                                {'C', 'A', 'C', 'A'},  /* 01 10 01 10 */
                                {'C', 'A', 'C', 'G'},  /* 01 10 01 11 */
                                {'C', 'A', 'A', 'T'},  /* 01 10 10 00 */
                                {'C', 'A', 'A', 'C'},  /* 01 10 10 01 */
                                {'C', 'A', 'A', 'A'},  /* 01 10 10 10 */
                                {'C', 'A', 'A', 'G'},  /* 01 10 10 11 */
                                {'C', 'A', 'G', 'T'},  /* 01 10 11 00 */
                                {'C', 'A', 'G', 'C'},  /* 01 10 11 01 */
                                {'C', 'A', 'G', 'A'},  /* 01 10 11 10 */
                                {'C', 'A', 'G', 'G'},  /* 01 10 11 11 */
                                {'C', 'G', 'T', 'T'},  /* 01 11 00 00 */
                                {'C', 'G', 'T', 'C'},  /* 01 11 00 01 */
                                {'C', 'G', 'T', 'A'},  /* 01 11 00 10 */
                                {'C', 'G', 'T', 'G'},  /* 01 11 00 11 */
                                {'C', 'G', 'C', 'T'},  /* 01 11 01 00 */
                                {'C', 'G', 'C', 'C'},  /* 01 11 01 01 */
                                {'C', 'G', 'C', 'A'},  /* 01 11 01 10 */
                                {'C', 'G', 'C', 'G'},  /* 01 11 01 11 */
                                {'C', 'G', 'A', 'T'},  /* 01 11 10 00 */
                                {'C', 'G', 'A', 'C'},  /* 01 11 10 01 */
                                {'C', 'G', 'A', 'A'},  /* 01 11 10 10 */
                                {'C', 'G', 'A', 'G'},  /* 01 11 10 11 */
                                {'C', 'G', 'G', 'T'},  /* 01 11 11 00 */
                                {'C', 'G', 'G', 'C'},  /* 01 11 11 01 */
                                {'C', 'G', 'G', 'A'},  /* 01 11 11 10 */
                                {'C', 'G', 'G', 'G'},  /* 01 11 11 11 */
                                {'A', 'T', 'T', 'T'},  /* 10 00 00 00 */
                                {'A', 'T', 'T', 'C'},  /* 10 00 00 01 */
                                {'A', 'T', 'T', 'A'},  /* 10 00 00 10 */
                                {'A', 'T', 'T', 'G'},  /* 10 00 00 11 */
                                {'A', 'T', 'C', 'T'},  /* 10 00 01 00 */
                                {'A', 'T', 'C', 'C'},  /* 10 00 01 01 */
                                {'A', 'T', 'C', 'A'},  /* 10 00 01 10 */
                                {'A', 'T', 'C', 'G'},  /* 10 00 01 11 */
                                {'A', 'T', 'A', 'T'},  /* 10 00 10 00 */
                                {'A', 'T', 'A', 'C'},  /* 10 00 10 01 */
                                {'A', 'T', 'A', 'A'},  /* 10 00 10 10 */
                                {'A', 'T', 'A', 'G'},  /* 10 00 10 11 */
                                {'A', 'T', 'G', 'T'},  /* 10 00 11 00 */
                                {'A', 'T', 'G', 'C'},  /* 10 00 11 01 */
                                {'A', 'T', 'G', 'A'},  /* 10 00 11 10 */
                                {'A', 'T', 'G', 'G'},  /* 10 00 11 11 */
                                {'A', 'C', 'T', 'T'},  /* 10 01 00 00 */
                                {'A', 'C', 'T', 'C'},  /* 10 01 00 01 */
                                {'A', 'C', 'T', 'A'},  /* 10 01 00 10 */
                                {'A', 'C', 'T', 'G'},  /* 10 01 00 11 */
                                {'A', 'C', 'C', 'T'},  /* 10 01 01 00 */
                                {'A', 'C', 'C', 'C'},  /* 10 01 01 01 */
                                {'A', 'C', 'C', 'A'},  /* 10 01 01 10 */
                                {'A', 'C', 'C', 'G'},  /* 10 01 01 11 */
                                {'A', 'C', 'A', 'T'},  /* 10 01 10 00 */
                                {'A', 'C', 'A', 'C'},  /* 10 01 10 01 */
                                {'A', 'C', 'A', 'A'},  /* 10 01 10 10 */
                                {'A', 'C', 'A', 'G'},  /* 10 01 10 11 */
                                {'A', 'C', 'G', 'T'},  /* 10 01 11 00 */
                                {'A', 'C', 'G', 'C'},  /* 10 01 11 01 */
                                {'A', 'C', 'G', 'A'},  /* 10 01 11 10 */
                                {'A', 'C', 'G', 'G'},  /* 10 01 11 11 */
                                {'A', 'A', 'T', 'T'},  /* 10 10 00 00 */
                                {'A', 'A', 'T', 'C'},  /* 10 10 00 01 */
                                {'A', 'A', 'T', 'A'},  /* 10 10 00 10 */
                                {'A', 'A', 'T', 'G'},  /* 10 10 00 11 */
                                {'A', 'A', 'C', 'T'},  /* 10 10 01 00 */
                                {'A', 'A', 'C', 'C'},  /* 10 10 01 01 */
                                {'A', 'A', 'C', 'A'},  /* 10 10 01 10 */
                                {'A', 'A', 'C', 'G'},  /* 10 10 01 11 */
                                {'A', 'A', 'A', 'T'},  /* 10 10 10 00 */
                                {'A', 'A', 'A', 'C'},  /* 10 10 10 01 */
                                {'A', 'A', 'A', 'A'},  /* 10 10 10 10 */
                                {'A', 'A', 'A', 'G'},  /* 10 10 10 11 */
                                {'A', 'A', 'G', 'T'},  /* 10 10 11 00 */
                                {'A', 'A', 'G', 'C'},  /* 10 10 11 01 */
                                {'A', 'A', 'G', 'A'},  /* 10 10 11 10 */
                                {'A', 'A', 'G', 'G'},  /* 10 10 11 11 */
                                {'A', 'G', 'T', 'T'},  /* 10 11 00 00 */
                                {'A', 'G', 'T', 'C'},  /* 10 11 00 01 */
                                {'A', 'G', 'T', 'A'},  /* 10 11 00 10 */
                                {'A', 'G', 'T', 'G'},  /* 10 11 00 11 */
                                {'A', 'G', 'C', 'T'},  /* 10 11 01 00 */
                                {'A', 'G', 'C', 'C'},  /* 10 11 01 01 */
                                {'A', 'G', 'C', 'A'},  /* 10 11 01 10 */
                                {'A', 'G', 'C', 'G'},  /* 10 11 01 11 */
                                {'A', 'G', 'A', 'T'},  /* 10 11 10 00 */
                                {'A', 'G', 'A', 'C'},  /* 10 11 10 01 */
                                {'A', 'G', 'A', 'A'},  /* 10 11 10 10 */
                                {'A', 'G', 'A', 'G'},  /* 10 11 10 11 */
                                {'A', 'G', 'G', 'T'},  /* 10 11 11 00 */
                                {'A', 'G', 'G', 'C'},  /* 10 11 11 01 */
                                {'A', 'G', 'G', 'A'},  /* 10 11 11 10 */
                                {'A', 'G', 'G', 'G'},  /* 10 11 11 11 */
                                {'G', 'T', 'T', 'T'},  /* 11 00 00 00 */
                                {'G', 'T', 'T', 'C'},  /* 11 00 00 01 */
                                {'G', 'T', 'T', 'A'},  /* 11 00 00 10 */
                                {'G', 'T', 'T', 'G'},  /* 11 00 00 11 */
                                {'G', 'T', 'C', 'T'},  /* 11 00 01 00 */
                                {'G', 'T', 'C', 'C'},  /* 11 00 01 01 */
                                {'G', 'T', 'C', 'A'},  /* 11 00 01 10 */
                                {'G', 'T', 'C', 'G'},  /* 11 00 01 11 */
                                {'G', 'T', 'A', 'T'},  /* 11 00 10 00 */
                                {'G', 'T', 'A', 'C'},  /* 11 00 10 01 */
                                {'G', 'T', 'A', 'A'},  /* 11 00 10 10 */
                                {'G', 'T', 'A', 'G'},  /* 11 00 10 11 */
                                {'G', 'T', 'G', 'T'},  /* 11 00 11 00 */
                                {'G', 'T', 'G', 'C'},  /* 11 00 11 01 */
                                {'G', 'T', 'G', 'A'},  /* 11 00 11 10 */
                                {'G', 'T', 'G', 'G'},  /* 11 00 11 11 */
                                {'G', 'C', 'T', 'T'},  /* 11 01 00 00 */
                                {'G', 'C', 'T', 'C'},  /* 11 01 00 01 */
                                {'G', 'C', 'T', 'A'},  /* 11 01 00 10 */
                                {'G', 'C', 'T', 'G'},  /* 11 01 00 11 */
                                {'G', 'C', 'C', 'T'},  /* 11 01 01 00 */
                                {'G', 'C', 'C', 'C'},  /* 11 01 01 01 */
                                {'G', 'C', 'C', 'A'},  /* 11 01 01 10 */
                                {'G', 'C', 'C', 'G'},  /* 11 01 01 11 */
                                {'G', 'C', 'A', 'T'},  /* 11 01 10 00 */
                                {'G', 'C', 'A', 'C'},  /* 11 01 10 01 */
                                {'G', 'C', 'A', 'A'},  /* 11 01 10 10 */
                                {'G', 'C', 'A', 'G'},  /* 11 01 10 11 */
                                {'G', 'C', 'G', 'T'},  /* 11 01 11 00 */
                                {'G', 'C', 'G', 'C'},  /* 11 01 11 01 */
                                {'G', 'C', 'G', 'A'},  /* 11 01 11 10 */
                                {'G', 'C', 'G', 'G'},  /* 11 01 11 11 */
                                {'G', 'A', 'T', 'T'},  /* 11 10 00 00 */
                                {'G', 'A', 'T', 'C'},  /* 11 10 00 01 */
                                {'G', 'A', 'T', 'A'},  /* 11 10 00 10 */
                                {'G', 'A', 'T', 'G'},  /* 11 10 00 11 */
                                {'G', 'A', 'C', 'T'},  /* 11 10 01 00 */
                                {'G', 'A', 'C', 'C'},  /* 11 10 01 01 */
                                {'G', 'A', 'C', 'A'},  /* 11 10 01 10 */
                                {'G', 'A', 'C', 'G'},  /* 11 10 01 11 */
                                {'G', 'A', 'A', 'T'},  /* 11 10 10 00 */
                                {'G', 'A', 'A', 'C'},  /* 11 10 10 01 */
                                {'G', 'A', 'A', 'A'},  /* 11 10 10 10 */
                                {'G', 'A', 'A', 'G'},  /* 11 10 10 11 */
                                {'G', 'A', 'G', 'T'},  /* 11 10 11 00 */
                                {'G', 'A', 'G', 'C'},  /* 11 10 11 01 */
                                {'G', 'A', 'G', 'A'},  /* 11 10 11 10 */
                                {'G', 'A', 'G', 'G'},  /* 11 10 11 11 */
                                {'G', 'G', 'T', 'T'},  /* 11 11 00 00 */
                                {'G', 'G', 'T', 'C'},  /* 11 11 00 01 */
                                {'G', 'G', 'T', 'A'},  /* 11 11 00 10 */
                                {'G', 'G', 'T', 'G'},  /* 11 11 00 11 */
                                {'G', 'G', 'C', 'T'},  /* 11 11 01 00 */
                                {'G', 'G', 'C', 'C'},  /* 11 11 01 01 */
                                {'G', 'G', 'C', 'A'},  /* 11 11 01 10 */
                                {'G', 'G', 'C', 'G'},  /* 11 11 01 11 */
                                {'G', 'G', 'A', 'T'},  /* 11 11 10 00 */
                                {'G', 'G', 'A', 'C'},  /* 11 11 10 01 */
                                {'G', 'G', 'A', 'A'},  /* 11 11 10 10 */
                                {'G', 'G', 'A', 'G'},  /* 11 11 10 11 */
                                {'G', 'G', 'G', 'T'},  /* 11 11 11 00 */
                                {'G', 'G', 'G', 'C'},  /* 11 11 11 01 */
                                {'G', 'G', 'G', 'A'},  /* 11 11 11 10 */
                                {'G', 'G', 'G', 'G'},  /* 11 11 11 11 */
                               };

static int
extract(const unsigned char* bytes, Py_ssize_t byteSize,
        Py_ssize_t start, Py_ssize_t end, char sequence[]) {
    Py_ssize_t i;
    const Py_ssize_t size = end - start;
    const Py_ssize_t byteStart = start / 4;
    const Py_ssize_t byteEnd = (end + 3) / 4;

    if (byteSize != byteEnd - byteStart) {
        PyErr_Format(PyExc_RuntimeError,
                     "unexpected number of bytes %u (expected %u)",
                     byteSize, byteEnd - byteStart);
        return -1;
    }

    start -= byteStart * 4;
    if (byteStart + 1 == byteEnd) {
        /* one byte only */
        memcpy(sequence, &(bases[*bytes][start]), size);
    }
    else {
        end -= byteEnd * 4;
        /* end is now a negative number equal to the distance to the byte end */
        memcpy(sequence, &(bases[*bytes][start]), 4 - start);
        bytes++;
        sequence += (4 - start);
        for (i = byteStart+1; i < byteEnd-1; i++, bytes++, sequence += 4)
            memcpy(sequence, bases[*bytes], 4);
        memcpy(sequence, bases[*bytes], end + 4);
        bytes++;
        bytes -= byteSize;
    }
    return 0;
}

static void
applyNs(char sequence[], Py_ssize_t start, Py_ssize_t end, Py_buffer *nBlocks)
{
    const Py_ssize_t nBlockCount = nBlocks->shape[0];
    const uint32_t* const nBlockPositions = nBlocks->buf;

    Py_ssize_t i;
    for (i = 0; i < nBlockCount; i++) {
        Py_ssize_t nBlockStart = nBlockPositions[2*i];
        Py_ssize_t nBlockEnd = nBlockPositions[2*i+1];
        if (nBlockEnd < start) continue;
        if (end < nBlockStart) break;
        if (nBlockStart < start) nBlockStart = start;
        if (end < nBlockEnd) nBlockEnd = end;
        memset(sequence + nBlockStart - start, 'N', nBlockEnd - nBlockStart);
    }
}

static void
applyMask(char sequence[], Py_ssize_t start, Py_ssize_t end,
          Py_buffer* maskBlocks)
{
    const Py_ssize_t maskBlockCount = maskBlocks->shape[0];
    const uint32_t* const maskBlockPositions = maskBlocks->buf;
    const char diff = 'a' - 'A';

    Py_ssize_t i;
    for (i = 0; i < maskBlockCount; i++) {
        Py_ssize_t j;
        Py_ssize_t maskBlockStart = maskBlockPositions[2*i];
        Py_ssize_t maskBlockEnd = maskBlockPositions[2*i+1];
        if (maskBlockEnd < start) continue;
        if (end < maskBlockStart) break;
        if (maskBlockStart < start) maskBlockStart = start;
        if (end < maskBlockEnd) maskBlockEnd = end;
        for (j = maskBlockStart - start; j < maskBlockEnd - start; j++)
            sequence[j] += diff;
    }
}

static int
blocks_converter(PyObject* object, void* pointer)
{
    const int flag = PyBUF_ND | PyBUF_FORMAT;
    Py_buffer *view = pointer;

    if (object == NULL) goto exit;

    if (PyObject_GetBuffer(object, view, flag) == -1) {
        PyErr_SetString(PyExc_RuntimeError, "blocks have unexpected format.");
        return 0;
    }

    if (view->itemsize != sizeof(uint32_t)
     || (strcmp(view->format, "I") != 0 && strcmp(view->format, "L") != 0 )) {
        PyErr_Format(PyExc_RuntimeError,
                     "blocks have incorrect data type (itemsize %zd, format %s)",
                     view->itemsize, view->format);
        goto exit;
    }
    if (view->ndim != 2) {
        PyErr_Format(PyExc_RuntimeError,
                     "blocks have incorrect rank %d (expected 2)", view->ndim);
        goto exit;
    }
    if (view->shape[1] != 2) {
        PyErr_Format(PyExc_RuntimeError,
                     "blocks should have two columns (found %zd)",
                     view->shape[1]);
        goto exit;
    }
    return Py_CLEANUP_SUPPORTED;

exit:
    PyBuffer_Release(view);
    return 0;
}

static char TwoBit_convert__doc__[] = "convert twoBit data to the DNA sequence, apply blocks of N's (representing unknown sequences) and masked (lower case) blocks, and return the sequence as a bytes object";

static PyObject*
TwoBit_convert(PyObject* Py_UNUSED(self), PyObject* args, PyObject* keywords)
{
    const unsigned char *data;
    Py_ssize_t start;
    Py_ssize_t end;
    Py_ssize_t step;
    Py_ssize_t size;
    Py_ssize_t length;
    Py_buffer nBlocks;
    Py_buffer maskBlocks;
    PyObject *object;
    char *sequence;

    static char* kwlist[] = {"data", "start", "end", "step",
                             "nBlocks", "maskBlocks", NULL};

    if (!PyArg_ParseTupleAndKeywords(args, keywords, "y#nnnO&O&", kwlist,
                                     &data, &length, &start, &end, &step,
                                     &blocks_converter, &nBlocks,
                                     &blocks_converter, &maskBlocks))
        return NULL;

    size = (end - start) / step;
    object = PyBytes_FromStringAndSize(NULL, size);
    if (!object) goto exit;

    sequence = PyBytes_AS_STRING(object);

    if (step == 1) {
        if (extract(data, length, start, end, sequence) < 0) {
            Py_DECREF(object);
            object = NULL;
            goto exit;
        }
        applyNs(sequence, start, end, &nBlocks);
        applyMask(sequence, start, end, &maskBlocks);
    }
    else {
        Py_ssize_t current, i;
        Py_ssize_t full_start, full_end;
        char* full_sequence;
        if (start <= end) {
            full_start = start;
            full_end = end;
            current = 0; /* first position in sequence */
        }
        else {
            full_start = end + 1;
            full_end = start + 1;
            current = start - end - 1; /* last position in sequence */
        }
        full_sequence = PyMem_Malloc((full_end-full_start+1)*sizeof(char));
        full_sequence[full_end-full_start] = '\0';
        if (!full_sequence) {
            Py_DECREF(object);
            object = NULL;
            goto exit;
        }
        if (extract(data, length, full_start, full_end, full_sequence) < 0) {
            PyMem_Free(full_sequence);
            Py_DECREF(object);
            object = NULL;
            goto exit;
        }
        applyNs(full_sequence, full_start, full_end, &nBlocks);
        applyMask(full_sequence, full_start, full_end, &maskBlocks);
        for (i = 0; i < size; current += step, i++)
            sequence[i] = full_sequence[current];
        PyMem_Free(full_sequence);
    }

exit:
    blocks_converter(NULL, &nBlocks);
    blocks_converter(NULL, &maskBlocks);
    return object;
}

static struct PyMethodDef _twoBitIO_methods[] = {
    {"convert",
     (PyCFunction)TwoBit_convert,
     METH_VARARGS | METH_KEYWORDS,
     TwoBit_convert__doc__
    },
    {NULL, NULL, 0, NULL}  /* Sentinel */
};


static struct PyModuleDef moduledef = {
    PyModuleDef_HEAD_INIT,
    .m_name = "_twoBitIO",
    .m_doc = "Parser for DNA sequence data in 2bit format",
    .m_size = -1,
    .m_methods = _twoBitIO_methods,
};

PyObject *
PyInit__twoBitIO(void)
{
    return PyModule_Create(&moduledef);
}
