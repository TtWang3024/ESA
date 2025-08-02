import sys
import random
import os
import numpy as np
import hoomd
import hoomd.hpmc

def parse_command_line():
    if len(sys.argv) != 21:
        sys.exit("Usage: script.py " "theta_a_cross Jeng_a_cross theta_w_cross Jeng_w_cross theta_x_cross Jeng_x_cross "
                 "theta_a_AAA Jeng_a_AAA theta_w_AAA Jeng_w_AAA theta_x_AAA Jeng_x_AAA "
                 "theta_a_BBB Jeng_a_BBB theta_w_BBB Jeng_w_BBB theta_x_BBB Jeng_x_BBB "
                 "decay_rate N_loops")

    return {
        'theta_a_cross': float(sys.argv[1]),
        'Jeng_a_cross': float(sys.argv[2]),
        'theta_w_cross': float(sys.argv[3]),
        'Jeng_w_cross': float(sys.argv[4]),
        'theta_x_cross': float(sys.argv[5]),
        'Jeng_x_cross': float(sys.argv[6]),
        'theta_a_AAA': float(sys.argv[7]),
        'Jeng_a_AAA': float(sys.argv[8]),
        'theta_w_AAA': float(sys.argv[9]),
        'Jeng_w_AAA': float(sys.argv[10]),
        'theta_x_AAA': float(sys.argv[11]),
        'Jeng_x_AAA': float(sys.argv[12]),
        'theta_a_BBB': float(sys.argv[13]),
        'Jeng_a_BBB': float(sys.argv[14]),
        'theta_w_BBB': float(sys.argv[15]),
        'Jeng_w_BBB': float(sys.argv[16]),
        'theta_x_BBB': float(sys.argv[17]),
        'Jeng_x_BBB': float(sys.argv[18]),
        'decay_rate': float(sys.argv[19]),
        'N_loops': int(sys.argv[20])
    }

def create_positions(N, lattice_constant):
    positions = []
    for i in range(N):
        for j in range(N):
            for k in range(N):
                positions.append(((i - N / 2) * lattice_constant,
                                  (j - N / 2) * lattice_constant,
                                  (k - N / 2) * lattice_constant))
    return positions

def create_in_memory_snapshot(sim, positions, lattice_constant, N):
    if sim.device.communicator.rank == 0:
        N_total = len(positions)
        typeid = [0] * (N_total // 2) + [1] * (N_total - N_total // 2)
        random.shuffle(typeid)

        snap = hoomd.Snapshot()
        snap.particles.N = N_total
        snap.particles.position[:] = positions
        snap.particles.types = ['AAA', 'BBB']
        snap.particles.typeid[:] = typeid
        snap.particles.orientation[:] = [[1, 0, 0, 0]] * N_total
        snap.configuration.box = [N * lattice_constant] * 3 + [0, 0, 0]
    else:
        snap = hoomd.Snapshot()

    snap.communicator = sim.device.communicator

    return snap

def setup_simulation(sim):
    mc = hoomd.hpmc.integrate.ConvexPolyhedron(
        default_d=0.1,
        default_a=0.1,
        translation_move_probability=0.5,
        nselect=4
    )

    oct_vertices = [(-0.5, 0, 0), (0.5, 0, 0), (0, -0.5, 0),
                    (0, 0.5, 0), (0, 0, -0.5), (0, 0, 0.5)]

    mc.shape['AAA'] = {'vertices': oct_vertices}
    mc.shape['BBB'] = {'vertices': oct_vertices}

    sim.operations.integrator = mc
    return mc

def write_energy_string(data):
    """
    Generate a C++ energy function string for the HPMC potential.
    
    Data array expected order:
        data[0]  = r_cut,

        data[1]  = theta_a_cross,
        data[2]  = Jeng_a_cross,
        data[3]  = theta_w_cross,
        data[4]  = Jeng_w_cross,
        data[5]  = theta_x_cross,
        data[6]  = Jeng_x_cross,

        data[7]  = theta_a_AAA,
        data[8]  = Jeng_a_AAA,
        data[9]  = theta_w_AAA,
        data[10] = Jeng_w_AAA,
        data[11] = theta_x_AAA,
        data[12] = Jeng_x_AAA,

        data[13] = theta_a_BBB,
        data[14] = Jeng_a_BBB,
        data[15] = theta_w_BBB,
        data[16] = Jeng_w_BBB,
        data[17] = theta_x_BBB,
        data[18] = Jeng_x_BBB
    Note: The potential forms below are examples. Adjust them to suit your model.
    """
    energy_code = f"""
    // Define cutoff and temperature parameters
    const float r_cut = {data[0]};
    const float kT_init = param_array[0];
    const float invt_kT = 1.0f / kT_init;
    
    // Compute inter-particle distance and avoid division by zero
    float r2 = dot(r_ij, r_ij);
    float rdist = sqrt(r2);
    if (rdist <= 1e-6)
        return 0.0f;
    
    // A common Lennard-Jones length scale (example)
    const float sigma_lj = 0.6;

    
    if (rdist < r_cut) {{
    
    // Declare the Variables in the Outer Scope
    float theta_a, Jeng_a, theta_w, Jeng_w, theta_x, Jeng_x;
    
        if (type_i == type_j) {{
            // Same-type interactions: AAA-AAA if type 0, BBB-BBB if type 1.
            if (type_i == 0) {{
                // AAA-AAA potential
                theta_a = {data[7]};
                Jeng_a = {data[8]};
                theta_w = {data[9]};
                Jeng_w = {data[10]};
                theta_x = {data[11]};
                Jeng_x = {data[12]};
                

            }} else {{
                // BBB-BBB potential
                theta_a = {data[13]};
                Jeng_a = {data[14]};
                theta_w = {data[15]};
                Jeng_w = {data[16]};
                theta_x = {data[17]};
                Jeng_x = {data[18]};               

            }}
        }} else {{
            // Different-type interactions (AAA-BBB): use patch potential calculation.
            theta_a = {data[1]};
            Jeng_a = {data[2]};
            theta_w = {data[3]};
            Jeng_w = {data[4]};
            theta_x = {data[5]};
            Jeng_x = {data[6]};
            }}
            
    // Calculate torque-related parameters
    const float theta_tor_a = theta_a * 2;
    const float theta_tor_w = theta_w * 2;
    const float theta_tor_x = theta_x * 2;
    
    // Define a clamp lambda to keep values within [-1, 1] for acos.
    auto clamp = [](float x) {{
        return fmax(-1.0f, fmin(1.0f, x));
    }};
    
    // Predefined unit vectors
    const Scalar3 unit_vectors_w[4] = {{
        make_scalar3(1/sqrt(3), 1/sqrt(3), 1/sqrt(3)),
        make_scalar3(1/sqrt(3), -1/sqrt(3), -1/sqrt(3)),
        make_scalar3(-1/sqrt(3), 1/sqrt(3), -1/sqrt(3)),
        make_scalar3(-1/sqrt(3), -1/sqrt(3), 1/sqrt(3))
    }};
    
    const Scalar3 unit_vectors_a[4] = {{
        make_scalar3(-1/sqrt(3), -1/sqrt(3), -1/sqrt(3)),
        make_scalar3(1/sqrt(3), 1/sqrt(3), -1/sqrt(3)),
        make_scalar3(1/sqrt(3), -1/sqrt(3), 1/sqrt(3)),
        make_scalar3(-1/sqrt(3), 1/sqrt(3), 1/sqrt(3))
    }};
    
    const vec3<float> norm_r = r_ij/rdist;
    vec3<float> rvw_i[4], rvw_j[4], rva_i[4], rva_j[4], proj_i[3], proj_j[3];
    float comp_iw[4], comp_jw[4], comp_ia[4], comp_ja[4];
    float compw_i, compw_j, compa_i, compa_j;
    float tor_wi[6], tor_ai[3], tor_w, tor_a;
    
    for (int i = 0; i < 4; ++i) {{
        rvw_i[i] = rotate(q_i, vec3<float>(unit_vectors_w[i]));
        rvw_j[i] = rotate(q_j, vec3<float>(unit_vectors_w[i]));
        rva_i[i] = rotate(q_i, vec3<float>(unit_vectors_a[i]));
        rva_j[i] = rotate(q_j, vec3<float>(unit_vectors_a[i]));
        
        comp_iw[i] = pow(acos(clamp(dot(norm_r, rvw_i[i]))), 2);
        comp_jw[i] = pow(acos(clamp(dot(-norm_r, rvw_j[i]))), 2);
        comp_ia[i] = pow(acos(clamp(dot(norm_r, rva_i[i]))), 2);
        comp_ja[i] = pow(acos(clamp(dot(-norm_r, rva_j[i]))), 2);
    }}
    
    compw_i = comp_iw[0];
    compw_j = comp_jw[0];
    compa_i = comp_ia[0];
    compa_j = comp_ja[0];
    int min_index_iw = 0, min_index_jw = 0, min_index_ia = 0, min_index_ja = 0;
    
    for (int i = 1; i < 4; ++i) {{
        if (comp_iw[i] < compw_i) {{
            compw_i = comp_iw[i];
            min_index_iw = i;
        }}
        if (comp_jw[i] < compw_j) {{
            compw_j = comp_jw[i];
            min_index_jw = i;
        }}
        if (comp_ia[i] < compa_i) {{
            compa_i = comp_ia[i];
            min_index_ia = i;
        }}
        if (comp_ja[i] < compa_j) {{
            compa_j = comp_ja[i];
            min_index_ja = i;
        }}   
    }}
    
    vec3<float> proj = rvw_i[0] - dot(rvw_i[0], norm_r) * norm_r;
    if (min_index_iw == 0)
        proj = rvw_i[2] - dot(rvw_i[2], norm_r) * norm_r;
    
    vec3<float> proj_norm = proj / sqrt(dot(proj, proj));
    if (dot(proj, proj) < 1e-6)
        return 0.0f;
    
    int numj = 0;
    for (int i = 0; i < 4; ++i) {{
        if (i != min_index_jw) {{
            proj_j[numj] = rvw_j[i] - dot(rvw_j[i], norm_r) * norm_r;
            numj++;
        }}
    }}
    
    for (int i = 0; i < 3; ++i) {{
        proj_j[i] = proj_j[i] / sqrt(dot(proj_j[i], proj_j[i]));
        float dot_product = dot(proj_norm, proj_j[i]);
        tor_wi[i] = sqrt(pow(acos(clamp(dot_product)) - 1.0472, 2));
        tor_wi[i+3] = sqrt(pow(acos(clamp(dot_product)) + 1.0472, 2));
        tor_ai[i] = sqrt(pow(acos(clamp(dot_product)), 2));
    }}
    
    tor_w = tor_wi[0];
    for (int i = 1; i < 6; ++i)
        if (tor_wi[i] < tor_w)
            tor_w = tor_wi[i];
    
    tor_a = tor_ai[0];
    for (int i = 1; i < 3; ++i)
        if (tor_ai[i] < tor_a)
            tor_a = tor_ai[i];
    
    // Energy terms: arene-window, arene-arene, window-window
    float lj_term = (pow(sigma_lj / rdist, 12) - pow(sigma_lj / rdist, 6));
    float term_x = (
        exp(-compa_j / (2 * theta_x * theta_x)) *
        exp(-compw_i / (2 * theta_x * theta_x)) +
        exp(-compw_j / (2 * theta_x * theta_x)) *
        exp(-compa_i / (2 * theta_x * theta_x))
    ) * exp(-tor_a * tor_a / (2 * theta_tor_x * theta_tor_x));

    float term_a = exp(-compa_j / (2 * theta_a * theta_a)) *
                exp(-compa_i / (2 * theta_a * theta_a)) *
                exp(-tor_a * tor_a / (2 * theta_tor_a * theta_tor_a));

    float term_w = exp(-compw_i / (2 * theta_w * theta_w)) *
                exp(-compw_j / (2 * theta_w * theta_w)) *
                exp(-tor_w * tor_w / (2 * theta_tor_w * theta_tor_w));

    float patch_potential = (Jeng_x * term_x + Jeng_a * term_a + Jeng_w * term_w) * lj_term;

    return invt_kT * patch_potential;

}} else {{
    return 0.0f;
}}
"""
    return energy_code

def setup_logging(sim, mc, patch, log_tag, kT_start, N_loops):
    gsd_filename = f'output/HOOMD_phase_{log_tag}_{kT_start}.gsd'
    log_filename = f'output/HOOMD_phase_{log_tag}_{kT_start}.log'

    logger = hoomd.logging.Logger(categories=['scalar', 'string'])
    logger.add(mc, quantities=['overlaps'])
    logger.add(patch, quantities=['energy'])
    logger.add(sim, quantities=['timestep'])
    logger[('kT',)] = (lambda: patch.param_array[0], 'scalar')

    logger_trj = hoomd.logging.Logger()
    logger_trj.add(mc, quantities=['type_shapes'])

    write_period = N_loops * 10

    gsd_writer = hoomd.write.GSD(
        filename=gsd_filename,
        trigger=hoomd.trigger.Periodic(write_period),
        mode='wb',
        filter=hoomd.filter.All(),
        logger=logger_trj
    )
    sim.operations.writers.append(gsd_writer)

    table_file = open(log_filename, 'w')
    table_writer = hoomd.write.Table(
        trigger=hoomd.trigger.Periodic(write_period),
        logger=logger,
        output=table_file
    )
    sim.operations.writers.append(table_writer)

    return gsd_writer, table_file

def run_simulation(sim, mc, patch, gsd_writer, table_file, decay_rate, N_loops):
    kT = patch.param_array[0]
    for temp_step in range(25):
        kT *= decay_rate
        patch.param_array[0] = kT
        mc.pair_potential = patch

        for i in range(N_loops):
            sim.run(100)
            print(f'Temperature step {temp_step+1}/25, Loop {i+1}/{N_loops}')

    gsd_writer.flush()
    # table_file.close()

def main():
    params = parse_command_line()
    r_cut = 1.1
    kT_start = 1.5
    lattice_constant = 1.5
    N = 4
    seed = random.randint(1, 65535)

    decay_rate = params['decay_rate']
    N_loops = params['N_loops']

    data = [
        r_cut,
        params['theta_a_cross'], params['Jeng_a_cross'],
        params['theta_w_cross'], params['Jeng_w_cross'],
        params['theta_x_cross'], params['Jeng_x_cross'],
        params['theta_a_AAA'], params['Jeng_a_AAA'],
        params['theta_w_AAA'], params['Jeng_w_AAA'],
        params['theta_x_AAA'], params['Jeng_x_AAA'],
        params['theta_a_BBB'], params['Jeng_a_BBB'],
        params['theta_w_BBB'], params['Jeng_w_BBB'],
        params['theta_x_BBB'], params['Jeng_x_BBB']
    ]

    log_tag = (
        f"cross_{params['theta_a_cross']:.2f}_{int(params['Jeng_a_cross'])}_"
        f"{params['theta_w_cross']:.2f}_{int(params['Jeng_w_cross'])}_"
        f"{params['theta_x_cross']:.2f}_{int(params['Jeng_x_cross'])}_"
        f"AAA_{params['theta_a_AAA']:.2f}_{int(params['Jeng_a_AAA'])}_"
        f"{params['theta_w_AAA']:.2f}_{int(params['Jeng_w_AAA'])}_"
        f"{params['theta_x_AAA']:.2f}_{int(params['Jeng_x_AAA'])}_"
        f"BBB_{params['theta_a_BBB']:.2f}_{int(params['Jeng_a_BBB'])}_"
        f"{params['theta_w_BBB']:.2f}_{int(params['Jeng_w_BBB'])}_"
        f"{params['theta_x_BBB']:.2f}_{int(params['Jeng_x_BBB'])}_"
        f"loop_{int(N_loops)}_kT_{decay_rate:.2f}"
    )

    os.makedirs("output", exist_ok=True)

    device = hoomd.device.CPU()
    sim = hoomd.Simulation(device=device, seed=seed)

    positions = create_positions(N, lattice_constant)

    snapshot = create_in_memory_snapshot(sim, positions, lattice_constant, N)

    # Broadcast the snapshot from rank 0 to all other ranks
    snapshot.communicator = sim.device.communicator
    sim.device.communicator.barrier_all()

    # === This must come immediately after snapshot is created ===
    sim.create_state_from_snapshot(snapshot)

    # sim.device.communicator.barrier_all()

    mc = setup_simulation(sim)

    energy_code = write_energy_string(data)
    patch = hoomd.hpmc.pair.user.CPPPotential(
        r_cut=r_cut,
        code=energy_code,
        param_array=[kT_start]
    )
    mc.pair_potential = patch

    gsd_writer, table_file = setup_logging(sim, mc, patch, log_tag, kT_start, N_loops)
    run_simulation(sim, mc, patch, gsd_writer, table_file, decay_rate, N_loops)

if __name__ == "__main__":
    main()