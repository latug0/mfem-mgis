/*!
 * \file   include/MFEMMGIS/OutputStream.hxx
 * \brief
 * \author Guillaume Latu
 * \date   31/08/2021
 */

#ifndef LIB_MFEM_MGIS_OUTPUTSTREAM_HXX
#define LIB_MFEM_MGIS_OUTPUTSTREAM_HXX

#include <iostream>
#include "MFEMMGIS/Config.hxx"

#define MFEM_MGIS_VISIBILITY_LOCAL MGIS_VISIBILITY_LOCAL

#if defined _WIN32 || defined _WIN64 || defined __CYGWIN__
#if defined MFEMMGIS_EXPORTS
#define MFEM_MGIS_EXPORT MGIS_VISIBILITY_EXPORT
#else /* defined MFEMMGIS_EXPORTS */
#ifndef MFEM_MGIS_STATIC_BUILD
#define MFEM_MGIS_EXPORT MGIS_VISIBILITY_IMPORT
#else /* MFEM_MGIS_STATIC_BUILD */
#define MFEM_MGIS_EXPORT
#endif /* MFEM_MGIS_STATIC_BUILD */
#endif /* defined MFEMMGIS_EXPORTS */
#else  /* defined _WIN32 || defined _WIN64 || defined __CYGWIN__ */
#define MFEM_MGIS_EXPORT MGIS_VISIBILITY_EXPORT
#endif /* */

namespace mfem_mgis {

  class MFEM_MGIS_EXPORT OutputStream : public std::ostream {

  public:
      OutputStream(std::ostream& os)
	: std::ostream(os.rdbuf())
	{ }

    
      OutputStream &operator<<(std::ostream &(*input)(std::ostream &)) {
	if (mfem_mgis::getMPIrank() == 0) {
	  static_cast<std::ostream&>(*this) << input;
	}
	return *this;
      }
  };
 
}  // namespace mfem_mgis

#endif /* LIB_MFEM_MGIS_OUTPUTSTREAM_HXX */
