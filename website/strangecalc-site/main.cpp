// SPDX-License-Identifier: GPL-2.0-or-later
#include "StrangeCalculator.h"
#include <string>


/***********************************************************************************************
 * Main function
 **********************************************************************************************/
int main(int argc, char *argv[])
{
  // Construct string containing command line arguments
  // --------------------------------------------------
  --argc;
  std::string arguments("");
  
  for(int i = 0; i < argc; ++i)
    arguments.append(argv[i + 1]).append(" ");

  // Create StrangeCalculator object and perform requested calculation
  // -----------------------------------------------------------------
  StrangeCalculator calculator(arguments);
  calculator.performCalculation();

  return 0;
}
