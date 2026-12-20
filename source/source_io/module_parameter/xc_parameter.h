#ifndef XC_PARAMETER_H
#define XC_PARAMETER_H

#include <string>
#include <vector>

struct XC_Input_para
{
    std::string dft_functional = "default"; ///< input DFT functional.
    std::string device_xc = "cpu";          ///< Device for Libxc LDA/GGA potential evaluation.
    double xc_temperature = 0.0;            ///< only relevant if finite temperature functional is used

    /*
     * the following two sets of parameters are for the XC parameterization.
     * The first element should be the LibXC id, to assign the analytical
     * form of the eXchange and Correlation part of the functional.
     *
     * Starting from the second parameter, the parameters are the coefficients
     * of the functional. For example the M06-L functional, one should refer
     * to the source file (source code of LibXC)
     *
     * src/mgga_x_m06l.c
     *
     * the implementation can be found in the file
     *
     * src/maple2c/mgga_exc/mgga_x_m06l.c.
     *
     * There are 18 parameters for the exchange part, so the whole length of
     * the xc_exch_ext should be 19. (MGGA_X_M06L, id = 203)
     *
     * Likewise, the correlation part can be found in corresponding files.
     *
     * These vectors are empty unless the user explicitly requests an
     * override. This leaves the version-specific default parameters under
     * Libxc's control.
     */
    std::vector<double> xc_exch_ext = {};
    std::vector<double> xc_corr_ext = {};
    std::string tb09_augmentation = "off";
};

#endif
