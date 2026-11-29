// SPDX-License-Identifier: GPL-2.0-or-later
#ifndef UTIL_H
#define UTIL_H

#include <string>
#include <vector>

class Util
{
 public:
  static std::string column(int, std::string);
  static std::string getValue(const std::string&, std::string);
  // Report an error in the calculator's arguments on stderr ("ERROR: ...") and exit with status 1.
  [[noreturn]] static void fail(const std::string&);
  
  template<class T>
  static void storeItems(std::string itemString, std::vector<T>& itemList)
    {
      size_t pos1 = 0, pos2 = pos1;

      while(pos2 != std::string::npos)
	{
	  pos2 = itemString.find(',', pos1);
	  itemList.push_back(itemString.substr(pos1, (pos2 != std::string::npos ?
						      pos2 : itemString.length()) - pos1));
	  pos1 = pos2 + 1;
	}
    }

 private:
  static int getLength(std::string);
};

#endif
