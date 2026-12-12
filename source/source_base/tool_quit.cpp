#include "tool_quit.h"
#ifdef __MPI
#include "mpi.h"
#endif

#ifdef __NORMAL

#else
#include "global_file.h"
#include "global_variable.h"
#include "memory.h"
#include "timer.h"
#endif

namespace ModuleBase
{
namespace
{
std::string g_quit_out_dir;
std::string g_quit_calculation;
QuitHook g_quit_hook;
} // namespace

void set_quit_out_dir(const std::string &dir) { g_quit_out_dir = dir; }

const std::string &get_global_out_dir() { return g_quit_out_dir; }

void set_quit_calculation(const std::string &calculation) { g_quit_calculation = calculation; }

void register_quit_hook(QuitHook hook) { g_quit_hook = std::move(hook); }

void clear_quit_hook() { g_quit_hook = nullptr; }

//==========================================================
// GLOBAL FUNCTION :
// NAME : WARNING( write information into GlobalV::ofs_warning)
// NAME : QUIT( exit the running program)
// NAME : WARNING_QUIT( write information into
// 		  GlobalV::ofs_warning , and then quit)
//==========================================================
void WARNING(const std::string &file, const std::string &description)
{
#ifdef __NORMAL

#else

    if (GlobalV::MY_RANK == 0)
    {
        //		std::cout << "\n "<<file<<"  Warning : "<<description<<std::endl;
        GlobalV::ofs_warning << " " << file << "  warning : " << description << std::endl;
    }
#endif
    return;
}

void QUIT() { QUIT(0); }

void QUIT(int ret)
{

#ifdef __NORMAL
#else
    ModuleBase::timer::finish(GlobalV::ofs_running, !GlobalV::MY_RANK, false);
    ModuleBase::Global_File::close_all_log(GlobalV::MY_RANK);
    std::cout << " See output information in : " << g_quit_out_dir << std::endl;
#endif

    exit(ret);
}

void WARNING_QUIT(const std::string &file, const std::string &description)
{
    WARNING_QUIT(file, description, 1);

#ifdef __MPI /* if it is MPI run, finalize first, then exit */
    std::cout << "Detecting if MPI has been initialized..." << std::endl;
    int is_initialized = 0;
    MPI_Initialized(&is_initialized);
    if (is_initialized)
    {
        std::cout << "Terminating ABACUS with multiprocessing environment." << std::endl;
        MPI_Finalize();
    }
    else
    {
        std::cout << "MPI has not been initialized. Quit normally." << std::endl;
    }
    /* but seems this is the only correct way to terminate the MPI */
#endif
}

void WARNING_QUIT(const std::string &file, const std::string &description, int ret)
{
#ifdef __NORMAL

    std::cout << " ---------------------------------------------------------" << std::endl;
    std::cout << "                         !NOTICE!                         " << std::endl;
    std::cout << " ---------------------------------------------------------" << std::endl;
    std::cout << " For detailed manual of ABACUS, please see the website" << std::endl;
    std::cout << " https://abacus.deepmodeling.com" << std::endl;
    std::cout << " For any questions, propose issues on the website" << std::endl;
    std::cout << " https://github.com/deepmodeling/abacus-develop/issues" << std::endl;

#else
    std::cout << " " << std::endl;
    std::cout << " ---------------------------------------------------------" << std::endl;
    std::cout << "                         !NOTICE!                         " << std::endl;
    std::cout << " ---------------------------------------------------------" << std::endl;
    std::cout << " " << std::endl;
    std::cout << " " << description << std::endl;
    std::cout << " CHECK IN FILE : " << g_quit_out_dir << "warning.log" << std::endl;
    std::cout << " " << std::endl;
    std::cout << " For detailed manual of ABACUS, please see the website" << std::endl;
    std::cout << " https://abacus.deepmodeling.com" << std::endl;
    std::cout << " For any questions, propose issues on the website" << std::endl;
    std::cout << " https://github.com/deepmodeling/abacus-develop/issues" << std::endl;
    std::cout << " ---------------------------------------------------------" << std::endl;
    std::cout << "                         !NOTICE!                         " << std::endl;
    std::cout << " ---------------------------------------------------------" << std::endl;

    GlobalV::ofs_running << " ---------------------------------------------------------" << std::endl;
    GlobalV::ofs_running << "                         !NOTICE!                         " << std::endl;
    GlobalV::ofs_running << " ---------------------------------------------------------" << std::endl;
    GlobalV::ofs_running << std::endl;
    GlobalV::ofs_running << " " << description << " (exit code " << ret << ")" << std::endl;
    GlobalV::ofs_running << " CHECK IN FILE : " << g_quit_out_dir << "warning.log" << std::endl;
    GlobalV::ofs_running << std::endl;
    GlobalV::ofs_running << " For detailed manual of ABACUS, please see the website" << std::endl;
    GlobalV::ofs_running << " https://abacus.deepmodeling.com" << std::endl;
    GlobalV::ofs_running << " For any questions, propose issues on the website" << std::endl;
    GlobalV::ofs_running << " https://github.com/deepmodeling/abacus-develop/issues" << std::endl;
    GlobalV::ofs_running << " ---------------------------------------------------------" << std::endl;
    GlobalV::ofs_running << "                         NOTICE                           " << std::endl;
    GlobalV::ofs_running << " ---------------------------------------------------------" << std::endl;

    WARNING(file, description);
    GlobalV::ofs_running << " Check in file : " << g_quit_out_dir << "warning.log" << std::endl;

    std::cout << " EXIT CODE : " << ret << std::endl;

    // The top-level quit hook records why the run terminated; it runs after
    // warning.log carries the message and before the MPI-safe exit path.
    if (g_quit_hook != nullptr)
    {
        g_quit_hook(file, description, ret);
    }

#endif

    QUIT(ret);
}

// Check and print warning information for all cores.
// Maybe in the future warning.log should be replaced by error.log.
void CHECK_WARNING_QUIT(const bool error_in, const std::string &file, const std::string &description)
{
#ifdef __NORMAL
    if (error_in)
    {
        std::cout << description << std::endl;
    }
#else
    if (error_in)
    {
        // All cores will print inforamtion
        std::cout.clear();
        if (!GlobalV::ofs_running.is_open())
        {
            std::string logfile = g_quit_out_dir + "running_" + g_quit_calculation + ".log";
            GlobalV::ofs_running.open(logfile.c_str(), std::ios::app);
        }
        if (!GlobalV::ofs_warning.is_open())
        {
            std::string warningfile = g_quit_out_dir + "warning.log";
            GlobalV::ofs_warning.open(warningfile.c_str(), std::ios::app);
        }

        // print error information
        std::cout << " ---------------------------------------------------------" << std::endl;
        std::cout << " ERROR! " << description << std::endl;
        std::cout << " CHECK IN FILE : " << g_quit_out_dir << "warning.log" << std::endl;
        std::cout << " ---------------------------------------------------------" << std::endl;
        GlobalV::ofs_running << " ERROR! CHECK IN FILE : " << g_quit_out_dir << "warning.log" << std::endl;
        GlobalV::ofs_warning << std::endl;
        GlobalV::ofs_warning << " ERROR! " << file << ", core " << GlobalV::MY_RANK + 1 << ": " << description
                             << std::endl;
        GlobalV::ofs_warning << std::endl;
        exit(1);
    }
#endif
    return;
}

} // namespace ModuleBase
