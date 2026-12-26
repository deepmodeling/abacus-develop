#ifndef FILENAME_H
#define FILENAME_H
#include <string>
#include <vector>

namespace ModuleIO
{

/**
 * Generates the filename of one output file.
 *
 * Every output file is built from the same fixed sequence of blocks:
 *
 *   directory + property
 *             + [i{band}]
 *             + [k{k-point}]
 *             + [s{spin}]
 *             + [g{ionic step}]
 *             + [e{electronic step}]
 *             + [b{band group}]
 *             + [_variant]
 *             + [_re|_im]
 *             + [_basis]
 *             + {".txt"|".dat"|".cube"}
 *
 * A block whose value is empty is omitted as a whole. All parameters are
 * mandatory: pass "" / -1 / 0 / false for the blocks that do not apply, so
 * that a missing argument is reported by the compiler instead of silently
 * falling back to a default.
 *
 * @param directory output directory, normally ending with '/'
 * @param property wf, chg, hk, sk, t, tk, vxc, vxcmo, vxck, vlk, vnlk, vhk, vexxk or dos
 * @param basis "pw", "nao" or ""
 * @param ik_local index of the k point within each pool, starting from 0; -1 omits the k block
 * @param ik2iktot map from the pool-local k index to the global k index
 * @param nspin number of spin channels: 1, 2 or 4
 * @param nkstot number of total k points (spin copies included)
 * @param out_type 1 for .txt, 2 for .dat, 3 for .cube
 * @param out_app_flag 0=fixed name overwritten at each write; 1=fixed name appended;
 *                     2=per-step name carrying the g{step} and e{iter} blocks
 * @param gamma_only gamma_only algorithm or not
 * @param istep index of the ionic step starting from 0; only mode 2 embeds it
 * @param iter index of the electronic step, already 1-based like the SCF loop
 *             (the first iteration is e1); only mode 2 embeds it
 * @param band 1-based band index; 0 omits the band block
 * @param component "re" or "im" for the real/imaginary part; "" omits it
 * @param band_group 1-based band group; 0 omits the band-group block
 * @param variant extra distinguishing token; "" omits it
 * @param spin explicit 1-based spin index; 0 derives it from nspin and the k index
 * @return The generated filename.
 */
std::string filename_output(
            const std::string &directory,
            const std::string &property,
            const std::string &basis,
            const int ik_local,
            const std::vector<int> &ik2iktot,
            const int nspin,
            const int nkstot,
            const int out_type,
            const int out_app_flag,
            const bool gamma_only,
            const int istep,
            const int iter,
            const int band,
            const std::string &component,
            const int band_group,
            const std::string &variant,
            const int spin);

}
#endif
