// SPDX-License-Identifier: GPL-2.0-or-later
#include <stdio.h>
__attribute__((constructor)) static void init(void){ setvbuf(stdout,NULL,_IONBF,0); }
