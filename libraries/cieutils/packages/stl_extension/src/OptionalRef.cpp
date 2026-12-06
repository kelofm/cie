// --- Internal Includes ---
#include "packages/stl_extension/inc/OptionalRef.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/exceptions.hpp"


namespace cie {


namespace detail {


[[noreturn]] void throwBadOptionalAccess() {
    CIE_THROW(Exception, "Bad optional access")
}


} // namespace detail


} // namespace cie
