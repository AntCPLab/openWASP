#include "wasp/test/utils/test_cli.h"
#include "wasp/wasp_pcs/wasp_pcs.h"

int main(int argc, char **argv)
{
    size_t log_size;
    if (argc != 2 || !test_cli::parse_log(argv[1], 13, 26, log_size))
        return test_cli::usage(argc, "test_wasp_pcs <log_size>");

    test_opt_pcs_packed_batch(log_size, 2);
    return 0;
}
