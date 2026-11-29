// Halo-exchange check for the 2D Blocks decomposition.
//
// It re-creates EXACTLY the decomposition and the four MPI_Sendrecv calls of
// src/heat_blocks.hpp (same MPI_Dims_create, MPI_Cart_create with reorder=0,
// same count_of/first_of, pitch = nx+2, same MPI_Type_vector column), but
// instead of a heat field every owned node holds a UNIQUE number that encodes
// its global position:  value(x, y) = y * (N + 1) + x + 1   (exact in double).
// After one exchange every ghost cell must hold the value of the owned node it
// mirrors (or stay at the sentinel -1 on a physical boundary, where the real
// solver keeps the Dirichlet value).  Any wrong neighbour, wrong tag, wrong
// stride or wrong count shows up as a mismatch.
//
// Usage: mpirun -np P ./halo_check N        (prints one summary line, rank 0)
// Exit status 0 = PASS, 1 = FAIL.
#include <mpi.h>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <vector>

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank = 0, P = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &P);
    const int N = (argc > 1) ? std::atoi(argv[1]) : 16;
    const int M = N - 1;

    int dims[2] = {0, 0};
    MPI_Dims_create(P, 2, dims);
    if (dims[0] > M || dims[1] > M) {
        if (rank == 0) std::printf("SKIP P=%d N=%d (too many blocks: %dx%d > %d)\n", P, N, dims[0], dims[1], M);
        MPI_Finalize();
        return 0;
    }
    int periods[2] = {0, 0};
    MPI_Comm cart;
    MPI_Cart_create(MPI_COMM_WORLD, 2, dims, periods, 0, &cart);
    MPI_Comm_rank(cart, &rank);
    int coords[2];
    MPI_Cart_coords(cart, rank, 2, coords);

    auto count_of = [&](int dim, int c) { return M / dims[dim] + (c < M % dims[dim] ? 1 : 0); };
    auto first_of = [&](int dim, int c) { return 1 + c * (M / dims[dim]) + std::min(c, M % dims[dim]); };
    const int ny = count_of(0, coords[0]), nx = count_of(1, coords[1]);
    const int y0 = first_of(0, coords[0]), x0 = first_of(1, coords[1]);
    const int pitch = nx + 2;

    int down, up, left, right;
    MPI_Cart_shift(cart, 0, 1, &down, &up);
    MPI_Cart_shift(cart, 1, 1, &left, &right);

    long errors = 0;

    // (a) topology: each neighbour must be the process with the expected coordinates.
    auto check_neighbour = [&](int nb, int dy, int dx) {
        const int ey = coords[0] + dy, ex = coords[1] + dx;
        const bool inside = ey >= 0 && ey < dims[0] && ex >= 0 && ex < dims[1];
        if (!inside) { if (nb != MPI_PROC_NULL) ++errors; return; }
        int c[2];
        if (nb == MPI_PROC_NULL) { ++errors; return; }
        MPI_Cart_coords(cart, nb, 2, c);
        if (c[0] != ey || c[1] != ex) ++errors;
    };
    check_neighbour(down, -1, 0);
    check_neighbour(up, +1, 0);
    check_neighbour(left, 0, -1);
    check_neighbour(right, 0, +1);

    // (b) halo exchange with unique values.
    auto idx = [&](int i, int j) { return static_cast<std::size_t>(j) * pitch + i; };
    auto value = [&](int x, int y) { return static_cast<double>(y) * (N + 1) + x + 1; };
    std::vector<double> g(static_cast<std::size_t>(ny + 2) * pitch, -1.0);
    for (int j = 1; j <= ny; ++j)
        for (int i = 1; i <= nx; ++i) g[idx(i, j)] = value(x0 + i - 1, y0 + j - 1);

    MPI_Datatype column;
    MPI_Type_vector(ny, 1, pitch, MPI_DOUBLE, &column);
    MPI_Type_commit(&column);
    MPI_Sendrecv(&g[idx(1, ny)], nx, MPI_DOUBLE, up, 0, &g[idx(1, 0)], nx, MPI_DOUBLE, down, 0, cart, MPI_STATUS_IGNORE);
    MPI_Sendrecv(&g[idx(1, 1)], nx, MPI_DOUBLE, down, 1, &g[idx(1, ny + 1)], nx, MPI_DOUBLE, up, 1, cart, MPI_STATUS_IGNORE);
    MPI_Sendrecv(&g[idx(nx, 1)], 1, column, right, 2, &g[idx(0, 1)], 1, column, left, 2, cart, MPI_STATUS_IGNORE);
    MPI_Sendrecv(&g[idx(1, 1)], 1, column, left, 3, &g[idx(nx + 1, 1)], 1, column, right, 3, cart, MPI_STATUS_IGNORE);
    MPI_Type_free(&column);

    for (int i = 1; i <= nx; ++i) {                       // south / north ghost rows
        const double s = g[idx(i, 0)], n = g[idx(i, ny + 1)];
        if (s != (down == MPI_PROC_NULL ? -1.0 : value(x0 + i - 1, y0 - 1))) ++errors;
        if (n != (up == MPI_PROC_NULL ? -1.0 : value(x0 + i - 1, y0 + ny))) ++errors;
    }
    for (int j = 1; j <= ny; ++j) {                       // west / east ghost columns
        const double w = g[idx(0, j)], e = g[idx(nx + 1, j)];
        if (w != (left == MPI_PROC_NULL ? -1.0 : value(x0 - 1, y0 + j - 1))) ++errors;
        if (e != (right == MPI_PROC_NULL ? -1.0 : value(x0 + nx, y0 + j - 1))) ++errors;
    }
    for (int i : {0, nx + 1})                             // corners are never exchanged (5-point stencil)
        for (int j : {0, ny + 1})
            if (g[idx(i, j)] != -1.0) ++errors;

    // (c) the blocks must tile the M x M interior exactly once.
    long owned = static_cast<long>(nx) * ny, total = 0, err_total = 0;
    MPI_Allreduce(&owned, &total, 1, MPI_LONG, MPI_SUM, cart);
    if (total != static_cast<long>(M) * M) ++errors;
    MPI_Allreduce(&errors, &err_total, 1, MPI_LONG, MPI_SUM, cart);

    if (rank == 0)
        std::printf("%s P=%d N=%d grid=%dx%d (rows x cols) interior=%ldx%ld errors=%ld\n",
                    err_total == 0 ? "PASS" : "FAIL", P, N, dims[0], dims[1],
                    static_cast<long>(M), static_cast<long>(M), err_total);
    MPI_Comm_free(&cart);
    MPI_Finalize();
    return err_total == 0 ? 0 : 1;
}
