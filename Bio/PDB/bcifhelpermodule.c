#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <math.h>
#include <stdint.h>

static int
integer_unpack_u8(Py_buffer *in_view, Py_buffer *out_view)
{
    Py_ssize_t in_size = in_view->shape[0];
    Py_ssize_t out_size = out_view->shape[0];
    Py_ssize_t in_index = 0;
    Py_ssize_t out_index = 0;

    uint8_t *in_data = in_view->buf;
    uint32_t *out_data = out_view->buf;

    while (in_index < in_size) {
        uint32_t sum = in_data[in_index];

        if (sum == UINT8_MAX) {
            while (in_index + 1 < in_size) {
                in_index += 1;
                sum += in_data[in_index];

                if (in_data[in_index] != UINT8_MAX) {
                    break;
                }
            }
        }

        if (out_index == out_size) {
          PyErr_SetString(PyExc_ValueError,
                          "Not enough space to decode the packed integers");
          return 0;
        }

        out_data[out_index] = sum;
        in_index += 1;
        out_index += 1;
    }
    if (out_index != out_size) {
      PyErr_SetString(PyExc_ValueError,
                      "Too much space for the decoded packed integers");
      return 0;
    }
    return 1;
}

static int
integer_unpack_u16(Py_buffer *in_view, Py_buffer *out_view)
{
    Py_ssize_t in_size = in_view->shape[0];
    Py_ssize_t out_size = out_view->shape[0];
    Py_ssize_t in_index = 0;
    Py_ssize_t out_index = 0;

    uint16_t *in_data = in_view->buf;
    uint32_t *out_data = out_view->buf;

    while (in_index < in_size) {
        uint32_t sum = in_data[in_index];

        if (sum == UINT16_MAX) {
            while (in_index + 1 < in_size) {
                in_index += 1;
                sum += in_data[in_index];

                if (in_data[in_index] != UINT16_MAX) {
                    break;
                }
            }
        }

        if (out_index == out_size) {
          PyErr_SetString(PyExc_ValueError,
                          "Not enough space to decode the packed integers");
          return 0;
        }

        out_data[out_index] = sum;
        in_index += 1;
        out_index += 1;
    }
    if (out_index != out_size) {
      PyErr_SetString(PyExc_ValueError,
                      "Too much space for the decoded packed integers");
      return 0;
    }
    return 1;
}

static int
integer_unpack_i8(Py_buffer *in_view, Py_buffer *out_view)
{
    Py_ssize_t in_size = in_view->shape[0];
    Py_ssize_t out_size = out_view->shape[0];
    Py_ssize_t in_index = 0;
    Py_ssize_t out_index = 0;

    int8_t *in_data = in_view->buf;
    int32_t *out_data = out_view->buf;

    while (in_index < in_size) {
        int32_t sum = in_data[in_index];

        if (sum == INT8_MAX || sum == INT8_MIN) {
            while (in_index + 1 < in_size) {
                in_index += 1;
                sum += in_data[in_index];

                if (in_data[in_index] != INT8_MAX && in_data[in_index] != INT8_MIN) {
                    break;
                }
            }
        }

        if (out_index == out_size) {
          PyErr_SetString(PyExc_ValueError,
                          "Not enough space to decode the packed integers");
          return 0;
        }

        out_data[out_index] = sum;
        in_index += 1;
        out_index += 1;
    }
    if (out_index != out_size) {
      PyErr_SetString(PyExc_ValueError,
                      "Too much space for the decoded packed integers");
      return 0;
    }
    return 1;
}

static int
integer_unpack_i16(Py_buffer *in_view, Py_buffer *out_view)
{
    Py_ssize_t in_size = in_view->shape[0];
    Py_ssize_t out_size = out_view->shape[0];
    Py_ssize_t in_index = 0;
    Py_ssize_t out_index = 0;

    int16_t *in_data = in_view->buf;
    int32_t *out_data = out_view->buf;

    while (in_index < in_size) {
        int32_t sum = in_data[in_index];

        if (sum == INT16_MAX || sum == INT16_MIN) {
            while (in_index + 1 < in_size) {
                in_index += 1;
                sum += in_data[in_index];

                if (in_data[in_index] != INT16_MAX && in_data[in_index] != INT16_MIN) {
                    break;
                }
            }
        }

        if (out_index == out_size) {
          PyErr_SetString(PyExc_ValueError,
                          "Not enough space to decode the packed integers");
          return 0;
        }
        out_data[out_index] = sum;
        in_index += 1;
        out_index += 1;
    }
    if (out_index != out_size) {
      PyErr_SetString(PyExc_ValueError,
                      "Too much space for the decoded packed integers");
      return 0;
    }
    return 1;
}

static int valid_uint32_format(char format) {
  if (format == 'I') {
    return 1;
  }
  PyErr_Format(PyExc_ValueError,
               "Expected uint32 output buffer format, got: %c", format);
  return 0;
}
static int valid_int32_format(char format) {
  if (format == 'i') {
    return 1;
  }
  PyErr_Format(PyExc_ValueError,
               "Expected int32 output buffer format, got: %c", format);
  return 0;
}

static PyObject *
integer_unpack(PyObject *Py_UNUSED(self), PyObject *args)
{
    PyObject *in = NULL;
    PyObject *out = NULL;
    PyObject *result = NULL;

    if (!PyArg_ParseTuple(args, "OO", &in, &out)) {
        return NULL;
    }

    Py_buffer in_view, out_view;
    const int flags = PyBUF_ND | PyBUF_FORMAT;

    if (PyObject_GetBuffer(in, &in_view, flags) != 0) {
        return NULL;
    }
    if (PyObject_GetBuffer(out, &out_view, flags | PyBUF_WRITABLE) != 0) {
        PyBuffer_Release(&in_view);
        return NULL;
    }

    if (in_view.ndim != 1) {
        PyErr_SetString(PyExc_ValueError, "First argument should be one-dimensional.");
        goto exit;
    }
    if (out_view.ndim != 1) {
        PyErr_SetString(PyExc_ValueError, "Second argument should be one-dimensional.");
        goto exit;
    }
    
    const char in_format = in_view.format[0];
    const char out_format = out_view.format[0];

    int success;
    if (in_format == 'B') {
        if (!valid_uint32_format(out_format)) goto exit;
        success = integer_unpack_u8(&in_view, &out_view);
    }
    else if (in_format == 'H') {
        if (!valid_uint32_format(out_format)) goto exit;
        success = integer_unpack_u16(&in_view, &out_view);
    }
    else if (in_format == 'b') {
        if (!valid_int32_format(out_format)) goto exit;
        success = integer_unpack_i8(&in_view, &out_view);
    }
    else if (in_format == 'h') {
        if (!valid_int32_format(out_format)) goto exit;
        success = integer_unpack_i16(&in_view, &out_view);
    }
    else {
        PyErr_Format(PyExc_ValueError,
            "Unexpected input buffer format: %s",
            in_view.format);
        goto exit;
    }
    if (!success) {
      goto exit;
    }
    result = Py_None;
    Py_INCREF(Py_None);

exit:
    PyBuffer_Release(&in_view);
    PyBuffer_Release(&out_view);
    return result;
}

static PyMethodDef IntegerUnpackMethods[] = {
    {"integer_unpack", integer_unpack, METH_VARARGS, NULL},
    {NULL, NULL, 0, NULL}  /* Sentinel */
};

static struct PyModuleDef moduledef = {
    PyModuleDef_HEAD_INIT,
    .m_name = "_bcif_helper",
    .m_size = -1,
    .m_methods = IntegerUnpackMethods,
};

PyMODINIT_FUNC
PyInit__bcif_helper(void)
{
    PyObject *m;

    m = PyModule_Create(&moduledef);
    if (!m) {
        return NULL;
    }

    return m;
}
