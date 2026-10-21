/* Complete real translational tensor for one H2-Ar dipole component.
 * The driver sees only envelope_lab's system-independent ABI. Channel counts,
 * tensor ranks and radial/angular definitions belong to this model library.
 */
#ifndef _DEFAULT_SOURCE
#define _DEFAULT_SOURCE
#endif
#include "translational_components.h"

#ifndef COMPONENT_INDEX
#error Compile with COMPONENT_INDEX=0,1,2,3
#endif
#if COMPONENT_INDEX < 0 || COMPONENT_INDEX > 3
#error Invalid component index
#endif

/* q follows the driver's coordinates (Phi, Theta, R, ...); rotor coordinates
 * are unused. On any interface mismatch, leave out completely untouched.
 */
int envelope_lab(const double *q, size_t channels, double *out)
{
    const size_t expected = (size_t)(2*h2ar_component_L(COMPONENT_INDEX) + 1);
    if (channels != expected || q == NULL || out == NULL)
        return -1;
    h2ar_translational_component(q, COMPONENT_INDEX, out);
    return 0;
}
