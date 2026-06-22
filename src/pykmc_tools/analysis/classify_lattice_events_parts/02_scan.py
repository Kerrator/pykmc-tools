# %%
# Cell 0b: Scan and load all NiAlH simulations (uses check_potential from lattice_map_events)

def scan_simulations(root):
    """Find all simulation directories that match REQUIRED_POTENTIAL."""
    sims = []
    for nvac_dir in sorted(root.iterdir()):
        if not nvac_dir.is_dir():
            continue
        m = re.match(r'(\d+)vac', nvac_dir.name)
        if not m:
            continue
        nvac = int(m.group(1))

        for temp_dir in sorted(nvac_dir.iterdir()):
            if not temp_dir.is_dir():
                continue
            m2 = re.match(r'T(\d+)', temp_dir.name)
            if not m2:
                continue
            temp = int(m2.group(1))

            for variant_dir in sorted(temp_dir.iterdir()):
                if not variant_dir.is_dir():
                    continue
                input_path = variant_dir / 'input.in'
                if not input_path.exists():
                    continue

                sim_config = read_sim_config(variant_dir)
                if not check_potential(sim_config):
                    continue

                sims.append({
                    'nvac': nvac,
                    'temp': temp,
                    'variant': variant_dir.name,
                    'path': variant_dir,
                    'potential': sim_config['potential'],
                })
    return sims


sims = scan_simulations(DATA_ROOT)
print(f'Found {len(sims)} {REQUIRED_POTENTIAL} simulations')

# Load all reference tables
all_events = []
load_failures = []

for sim in sims:
    ref_path = sim['path'] / 'reference_table.pickle'
    if not ref_path.exists():
        load_failures.append((sim, 'no pickle'))
        continue
    try:
        df = pd.read_pickle(ref_path)
        df = df.copy()
        df['nvac'] = sim['nvac']
        df['temp'] = sim['temp']
        df['sim_path'] = str(sim['path'])
        df['sim_label'] = f"{sim['nvac']}vac_T{sim['temp']}"
        all_events.append(df)
    except Exception as e:
        load_failures.append((sim, str(e)))

if load_failures:
    print(f'\nLoad failures ({len(load_failures)}):')
    for sim, err in load_failures:
        print(f'  {sim["nvac"]}vac T{sim["temp"]} {sim["variant"]}: {err}')

# Combine into master DataFrame
master = pd.concat(all_events, ignore_index=True)
print(f'\nTotal events loaded: {len(master)}')
print(f'Events under {BARRIER_CUTOFF} eV: {(master["energy_barrier"] < BARRIER_CUTOFF).sum()}')
print(f'\nPer-simulation summary:')
summary = master.groupby(['nvac', 'temp']).agg(
    n_total=('energy_barrier', 'count'),
    n_sub_cutoff=('energy_barrier', lambda x: (x < BARRIER_CUTOFF).sum()),
    ea_min=('energy_barrier', 'min'),
    ea_max=('energy_barrier', 'max'),
).reset_index()
print(summary.to_string(index=False))
