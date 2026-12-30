// Use external stdio calls, as in clients without the UCRT inline wrappers.
#define _NO_CRT_STDIO_INLINE
#include <stdio.h>
#include <windows.h>

#include "interfaces/highs_c_api.h"

int main(int argc, char** argv) {
  int major;
  if (sscanf_s(Highs_version(), "%d", &major) != 1) return 1;
  printf("HiGHS major version: %d\n", major);

  // A successful link can still bind printf to the wrong DLL.
  HMODULE highs = argc == 2 ? GetModuleHandleA(argv[1]) : NULL;
  if (!highs) return 1;
  const char* names[] = {"printf",
                         "fprintf",
                         "snprintf",
                         "sscanf",
                         "vsnprintf",
                         "vfprintf",
                         "sprintf_s",
                         "_scprintf",
                         "__local_stdio_printf_options",
                         "__local_stdio_scanf_options"};
  for (size_t i = 0; i < sizeof(names) / sizeof(names[0]); ++i) {
    if (GetProcAddress(highs, names[i])) {
      fprintf(stderr, "%s unexpectedly exports %s\n", argv[1], names[i]);
      return 1;
    }
  }
  return 0;
}
