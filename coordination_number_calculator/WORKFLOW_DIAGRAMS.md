# Coordination and Filter Workflow Diagrams

## Parquet to Polymorph JSON

```mermaid
flowchart TD
    A[Cleaned MP Parquet] --> B[Select ternary rows: nelements = 3]
    B --> C[Keep ICSD-positive rows]
    C --> D{Limit or sample requested?}
    D -->|Yes| E[Create smaller Parquet, e.g. random 50 rows]
    D -->|No| F[Use all qualifying rows]
    E --> G[Downloader reads selected Parquet]
    F --> G

    G --> H[Collect MP material IDs for each formula]
    H --> I[Check local structure cache]
    I --> J{Structure already cached?}
    J -->|Yes| K[Reuse cached structure]
    J -->|No| L[Retrieve structure from Materials Project API]
    L --> M[Write raw structure JSON per MP ID]
    K --> N[Analyzer scans cached structure JSONs]
    M --> N

    N --> O[Apply minimum and maximum atom-count bounds]
    O --> P{Structure within selected range?}
    P -->|No| Q[Skip structure]
    P -->|Yes| R[Read formula and structure]
    R --> S[Normalize formula into A/B/C order]
    S --> T[Guess oxidation states]
    T --> U{All oxidation states available?}
    U -->|Yes| V[Apply oxidation states to structure]
    U -->|No| W[Continue and record incomplete guess]
    V --> X[Run ChemEnv MultiWeights]
    W --> X
    X --> Y[Run CrystalNN]
    Y --> Z{CrystalNN failed or warned, and ChemEnv succeeded?}
    Z -->|Yes| AA[Use ChemEnv coordination numbers]
    Z -->|No| AB[Use CrystalNN coordination numbers]
    AA --> AC[For each A/B/C site, look up Shannon radius]
    AB --> AC

    AC --> AD{Selected CN available?}
    AD -->|No| AE{Radii available for element and charge?}
    AE -->|Yes| AF[Record all radius options; status all_cns]
    AE -->|No| AG[Record empty options; status unavailable]
    AD -->|Yes| AH{Exact CN entry in table?}
    AH -->|Yes| AI[Record exact radius option; status exact]
    AH -->|No| AJ[Choose nearest tabulated CN; ties go to lower CN]
    AJ --> AK[Record nearest radius option; status nearest_cn]

    AF --> AL[Group polymorph records by reduced formula]
    AG --> AL
    AI --> AL

    subgraph IN[Inputs]
        IN1[data/mp_with_icsd_labels_20260110_cleaned.parquet or --parquet sample]
        IN2[MP_API_KEY environment variable]
        IN3[Existing structure cache and atom-count limits]
    end
    subgraph REF[Reference files and code]
        RF1[data/shannon_radii_abulafia.csv]
        RF2[coordination_number_calculator/build_polymorph_reference.py]
    end
    subgraph OUT[Outputs]
        OUT1[data/mp_polymorph_cache/mp-ID.json raw structures]
        OUT2[Formula-level polymorph JSON files]
        OUT3[analysis_manifest.json]
    end
    IN1 --> G
    IN2 --> L
    IN3 --> O
    RF1 -. radius data .-> AC
    RF2 -. coordination helpers .-> X
    M --> OUT1
    AM --> OUT2
    AN --> OUT3
    classDef input fill:#e8f3ff,stroke:#2878b5,color:#111;
    classDef reference fill:#fff3d6,stroke:#ba8612,color:#111;
    classDef output fill:#e6f5e9,stroke:#34804a,color:#111;
    class IN1,IN2,IN3 input;
    class RF1,RF2 reference;
    class OUT1,OUT2,OUT3 output;
    AK --> AL
    AL --> AM[Write formula-level polymorph JSON]
    AM --> AN[Update analysis manifest for resume/checkpoint]
```

## Polymorph JSON References to R2

```mermaid
flowchart TD
    A[Load formula-level polymorph JSONs] --> B[Build R2 reference pool by chemistry class]
    B --> C[For each reference polymorph, read formula, oxidation states, and CNs]
    C --> D[Match references by stoichiometry and R2 chemistry rules]
    D --> E{Reference site has CN?}
    E -->|Yes| F[Use exact radius or nearest-CN radius]
    E -->|No| G[Use all tabulated radii for that element and charge]
    F --> H[Collect reference radii by A/B/X site]
    G --> H

    I[Evaluate candidate polymorph] --> J[Read its selected coordination numbers]
    J --> K[Look up candidate radii using exact or nearest-CN rule]
    K --> L[Compare each candidate-site radius against reference radii]
    H --> L
    L --> M{Each site within HR% of any reference radius?}
    M -->|Yes| N[Polymorph passes R2]
    M -->|No| O[Polymorph fails R2]
    N --> P{Any candidate polymorph passes?}
    O --> P
    P -->|Yes| Q[Compound passes R2]
    P -->|No| R[Compound fails R2]

    subgraph IN[Inputs]
        IN1[data/mp_with_icsd_labels_20260110_cleaned.parquet candidates]
        IN2[HR tolerance and selected R1 mode]
    end
    subgraph REF[Reference files]
        RF1[data/icsd_polymorph_reference_json_v2 formula records]
        RF2[data/shannon_radii_abulafia.csv]
    end
    subgraph OUT[Outputs]
        OUT1[Per-polymorph R2 result]
        OUT2[Per-compound R2 result: any polymorph passes]
    end
    IN1 --> I
    IN2 --> L
    RF1 -. polymorph reference records .-> A
    RF2 -. Shannon radii .-> K
    N --> OUT1
    O --> OUT1
    Q --> OUT2
    R --> OUT2
    classDef input fill:#e8f3ff,stroke:#2878b5,color:#111;
    classDef reference fill:#fff3d6,stroke:#ba8612,color:#111;
    classDef output fill:#e6f5e9,stroke:#34804a,color:#111;
    class IN1,IN2 input;
    class RF1,RF2 reference;
    class OUT1,OUT2 output;
```

## R1: Stoichiometry

```mermaid
flowchart TD
    A[Candidate formula] --> B[Calculate stoichiometry vector]
    B --> C[Load selected R1 reference vectors]
    C --> D{Exact vector match exists?}
    D -->|Yes| E[PASS: exact stoichiometry match]
    D -->|No| F[FAIL: no exact reference match]

    subgraph IN[Inputs]
        IN1[Candidate formula from MP parquet or experimental row]
    end
    subgraph REF[Reference files]
        RF1[data/class_stoich_reference_formula_order.csv default MP-scale R1]
        RF2[data/LITmp_AlkPnX.csv via --r1-reference litmp]
    end
    subgraph OUT[Outputs]
        OUT1[R1 FilterResult and pass/fail]
    end
    IN1 --> A
    RF1 -. default reference vectors .-> C
    RF2 -. optional legacy vectors .-> C
    E --> OUT1
    F --> OUT1
    classDef input fill:#e8f3ff,stroke:#2878b5,color:#111;
    classDef reference fill:#fff3d6,stroke:#ba8612,color:#111;
    classDef output fill:#e6f5e9,stroke:#34804a,color:#111;
    class IN1 input;
    class RF1,RF2 reference;
    class OUT1 output;
```

## R2: Ionic Radii

```mermaid
flowchart TD
    A[Candidate formula, oxidation states, and CNs] --> B[Assign A/B/X sites and stoichiometry]
    B --> C{Valid ternary site assignment?}
    C -->|No| D[FAIL: invalid composition]
    C -->|Yes| G[Calculate candidate radii using exact or nearest-CN lookup]
    G --> H{All candidate radii available?}
    H -->|No| I[FAIL: missing candidate radius]
    H -->|Yes| J{Optional size-consistency check enabled and rA < rB?}
    J -->|Yes| K[FAIL: A/B size inversion]
    J -->|No| L[Collect reference compounds at same stoichiometry]
    L --> M[Apply X-anion and B-charge restrictions unless loose matching]
    M --> N[Known reference CN: exact or nearest-CN radius]
    M --> O[Unknown reference CN: include every tabulated radius for ion]
    N --> P[Build reference radius lists for A/B/X]
    O --> P
    P --> Q{At least one usable reference radius?}
    Q -->|No| R[FAIL/undefined: no reference radii]
    Q -->|Yes| S[For each site compare candidate radius with reference radii]
    S --> T{MATCH_MODE is mean?}
    T -->|Yes| U[Compare with mean reference radius]
    T -->|No| V[Compare with closest individual reference radius]
    U --> W{Each site difference <= HR%?}
    V --> W
    W -->|Yes| X[PASS: all A/B/X sites pass]
    W -->|No| Y[FAIL: one or more sites exceed HR%]

    subgraph IN[Inputs]
        IN1[Candidate formula, oxidation states, CNs, and HR%]
    end
    subgraph REF[Reference files]
        RF1[data/icsd_polymorph_reference_json_v2 in MP-scale]
        RF2[data/LITmp_AlkPnX.csv in experimental workflow]
        RF3[data/shannon_radii_abulafia.csv]
    end
    subgraph OUT[Outputs]
        OUT1[R2 FilterResult with candidate radii and site comparisons]
    end
    IN1 --> A
    RF1 -. MP-scale reference records .-> L
    RF2 -. experimental reference records .-> L
    RF3 -. Shannon table .-> G
    X --> OUT1
    Y --> OUT1
    classDef input fill:#e8f3ff,stroke:#2878b5,color:#111;
    classDef reference fill:#fff3d6,stroke:#ba8612,color:#111;
    classDef output fill:#e6f5e9,stroke:#34804a,color:#111;
    class IN1 input;
    class RF1,RF2,RF3 reference;
    class OUT1 output;
```

## R3: Electronegativity

```mermaid
flowchart TD
    A[Candidate formula, oxidation states, HR%] --> B[Assign A/B/X sites and stoichiometry]
    B --> C{Valid ternary site assignment?}
    C -->|No| D[FAIL: invalid composition]
    C -->|Yes| E{Oxidation states supplied?}
    E -->|No| F[FAIL: R3 requires oxidation states for reference matching]
    E -->|Yes| G[Look up candidate Pauling EN for A/B/X]
    G --> H{All candidate EN values available?}
    H -->|No| I[FAIL: missing candidate EN]
    H -->|Yes| J[Collect references at same stoichiometry]
    J --> K[Apply X-anion and B-charge restrictions unless loose matching]
    K --> L[Collect reference EN values by site]
    L --> M{At least one usable reference EN?}
    M -->|No| N[FAIL/undefined: no reference values]
    M -->|Yes| O[Compare each candidate site to reference values]
    O --> P{MATCH_MODE is mean?}
    P -->|Yes| Q[Compare with mean reference EN]
    P -->|No| R[Compare with closest individual reference EN]
    Q --> S{Each site difference <= HR%?}
    R --> S
    S -->|Yes| T[PASS: all A/B/X sites pass]
    S -->|No| U[FAIL: one or more sites exceed HR%]

    subgraph IN[Inputs]
        IN1[Candidate formula, oxidation states, and HR%]
    end
    subgraph REF[Reference files and tables]
        RF1[data/icsd_polymorph_reference_json_v2 in MP-scale]
        RF2[data/LITmp_AlkPnX.csv in experimental workflow]
        RF3[Pauling EN table in synthbench/filters/data_tables.py]
    end
    subgraph OUT[Outputs]
        OUT1[R3 FilterResult with candidate EN and site comparisons]
    end
    IN1 --> A
    RF1 -. MP-scale reference records .-> J
    RF2 -. experimental reference records .-> J
    RF3 -. electronegativity values .-> G
    T --> OUT1
    U --> OUT1
    classDef input fill:#e8f3ff,stroke:#2878b5,color:#111;
    classDef reference fill:#fff3d6,stroke:#ba8612,color:#111;
    classDef output fill:#e6f5e9,stroke:#34804a,color:#111;
    class IN1 input;
    class RF1,RF2,RF3 reference;
    class OUT1 output;
```

## R4: Octahedral Factor

```mermaid
flowchart TD
    A[Candidate formula and oxidation states] --> B[Assign B and X sites]
    B --> C[Get B-site and X-site CNs; defaults are 6 and 6]
    C --> D[Look up rB and rX using exact or nearest-CN radii]
    D --> E{Both radii available?}
    E -->|No| F[FAIL/undefined: missing Shannon radius]
    E -->|Yes| G[Calculate mu = rB / rX]
    G --> H{0.414 <= mu <= 0.732?}
    H -->|Yes| I[PASS]
    H -->|No| J[FAIL]
    K[HR% input] -. ignored .-> G

    subgraph IN[Inputs]
        IN1[Candidate formula, oxidation states, optional B/X CNs]
    end
    subgraph REF[Reference data]
        RF1[data/shannon_radii_abulafia.csv]
        RF2[Fixed bounds 0.414 and 0.732 in r4_octahedral_factor.py]
    end
    subgraph OUT[Outputs]
        OUT1[R4 FilterResult with mu, radii, and window]
    end
    IN1 --> A
    RF1 -. Shannon lookup .-> D
    RF2 -. strict bounds .-> H
    I --> OUT1
    J --> OUT1
    classDef input fill:#e8f3ff,stroke:#2878b5,color:#111;
    classDef reference fill:#fff3d6,stroke:#ba8612,color:#111;
    classDef output fill:#e6f5e9,stroke:#34804a,color:#111;
    class IN1 input;
    class RF1,RF2 reference;
    class OUT1 output;
```

## R5: Goldschmidt Tolerance Factor

```mermaid
flowchart TD
    A[Candidate formula and oxidation states] --> B[Calculate stoichiometry]
    B --> C{Stoichiometry is ABX3?}
    C -->|No| D[FAIL: outside R5 scope]
    C -->|Yes| E[Assign A/B/X sites; default CNs are 12/6/6]
    E --> F[Look up rA, rB, rX using exact or nearest-CN radii]
    F --> G{All radii available?}
    G -->|No| H[FAIL/undefined: missing Shannon radius]
    G -->|Yes| I[Calculate t = (rA + rX) / (sqrt(2) * (rB + rX))]
    I --> J{0.80 <= t <= 1.00?}
    J -->|Yes| K[PASS]
    J -->|No| L[FAIL]
    M[HR% input] -. ignored .-> I

    subgraph IN[Inputs]
        IN1[Candidate formula, oxidation states, optional A/B/X CNs]
    end
    subgraph REF[Reference data]
        RF1[data/shannon_radii_abulafia.csv]
        RF2[Fixed bounds 0.80 and 1.00 in r5_goldschmidt.py]
    end
    subgraph OUT[Outputs]
        OUT1[R5 FilterResult with t, radii, and window]
    end
    IN1 --> A
    RF1 -. Shannon lookup .-> F
    RF2 -. strict bounds .-> J
    K --> OUT1
    L --> OUT1
    classDef input fill:#e8f3ff,stroke:#2878b5,color:#111;
    classDef reference fill:#fff3d6,stroke:#ba8612,color:#111;
    classDef output fill:#e6f5e9,stroke:#34804a,color:#111;
    class IN1 input;
    class RF1,RF2 reference;
    class OUT1 output;
```

## R6: Bartel Tau

```mermaid
flowchart TD
    A[Candidate formula, oxidation states, optional CNs] --> B[Assign A/B/X sites and stoichiometry]
    B --> C{Stoichiometry is ABX3?}
    C -->|No| D[FAIL: outside calibration scope]
    C -->|Yes| E[Use A as larger cation and B as smaller cation]
    E --> F[Look up rA, rB, rX using defaults 12/6/6 or supplied CNs]
    F --> G{All radii available?}
    G -->|No| H[FAIL/undefined: missing Shannon radius]
    G -->|Yes| I{rA > rB?}
    I -->|No| J[FAIL: site-assignment sanity check]
    I -->|Yes| K{A/X pair in CALIBRATED_AX?}
    K -->|No| L[FAIL: chemistry outside Bartel calibration]
    K -->|Yes| M[Calculate tau using Bartel equation]
    M --> N{tau < 4.18?}
    N -->|Yes| O[PASS]
    N -->|No| P[FAIL]
    Q[HR% input] -. ignored .-> M

    subgraph IN[Inputs]
        IN1[Candidate formula, oxidation states, optional A/B/X CNs]
    end
    subgraph REF[Reference data]
        RF1[data/shannon_radii_abulafia.csv]
        RF2[CALIBRATED_AX and tau cutoff 4.18 in r6_bartel_tau.py]
    end
    subgraph OUT[Outputs]
        OUT1[R6 FilterResult with tau, radii, and scope status]
    end
    IN1 --> A
    RF1 -. Shannon lookup .-> F
    RF2 -. calibrated chemistry and threshold .-> K
    O --> OUT1
    P --> OUT1
    classDef input fill:#e8f3ff,stroke:#2878b5,color:#111;
    classDef reference fill:#fff3d6,stroke:#ba8612,color:#111;
    classDef output fill:#e6f5e9,stroke:#34804a,color:#111;
    class IN1 input;
    class RF1,RF2 reference;
    class OUT1 output;
```

## MP-Scale Analysis: How the Filters Are Used

```mermaid
flowchart TD
    subgraph IN[Inputs]
        IN1[data/mp_with_icsd_labels_20260110_cleaned.parquet candidates and ICSD labels]
        IN2[data/icsd_polymorph_reference_json_v2 polymorph records]
        IN3[HR percent, strict or loose regime, any or mean matching]
        IN4[Oxidation-state cache or formula-based Pymatgen guesses]
    end

    subgraph REF[Reference files and code]
        RF1[data/class_stoich_reference_formula_order.csv default R1]
        RF2[data/LITmp_AlkPnX.csv optional legacy R1 via --r1-reference litmp]
        RF3[ICSD-positive ternary polymorph JSONs with oxidation-state guesses, grouped by class]
        RF4[data/shannon_radii_abulafia.csv used by R2]
        RF5[Pauling EN values in synthbench/filters/data_tables.py used by R3]
    end

    subgraph WF[MP-scale workflow]
        A[Load full MP candidate population]
        B[Keep ternary formulas and preserve ICSD truth labels]
        C[Assign one of seven chemistry classes]
        D[Get or compute oxidation-state guesses]
        E[Load ICSD-positive ternary references with oxidation-state guesses; no positive-B-charge gate]
        F[Apply leave-one-formula-out to R2/R3 references]
        G{Oxidation-state guess available?}
        H[R1: exact stoichiometry match against selected R1 reference]
        I[R2: Shannon radii by A/B/X site]
        J[Use candidate polymorph CNs; known reference CN uses exact or nearest radius; unknown reference CN contributes all radii]
        K[Require each site within HR% of any compatible reference radius]
        L[R3: Pauling EN by A/B/X site]
        M[Match stoichiometry; strict mode also matches X identity and B charge, regardless of sign]
        N[Require each site within HR% of any reference EN]
        O[Combine R1 AND R2 AND R3]
        P[Aggregate R2/R3 across polymorph variants: any variant passes]
        Q[Compute overall and per-class enrichment summaries]
        R[Store R2/R3/R1R2R3 as undefined; retain R1 result]
    end

    subgraph NOT[Filters outside current MP-scale runner]
        X[R4 Octahedral Factor, R5 Goldschmidt, R6 Bartel Tau]
    end

    subgraph OUT[Outputs]
        OUT1[One CSV row per MP ternary: pass_R1, pass_R2, pass_R3, pass_R1R2R3]
        OUT2[Oxidation-state cache JSON]
        OUT3[Figure 4 redraw unless --skip-figures]
    end

    IN1 --> A --> B --> C
    IN4 --> D
    C --> D --> G
    IN2 --> E
    RF3 --> E
    RF1 --> H
    RF2 -. optional R1 reference .-> H
    RF4 --> I
    RF5 --> L
    IN3 --> H
    IN3 --> K
    IN3 --> N
    E --> F
    B --> H
    B --> I
    B --> L
    G -->|No| R
    G -->|Yes| I
    G -->|Yes| L
    I --> J --> K --> P
    F --> J
    L --> M --> N --> P
    F --> M
    H --> O
    P --> O
    O --> Q
    H --> OUT1
    P --> OUT1
    O --> OUT1
    R --> OUT1
    D --> OUT2
    Q --> OUT3

    classDef input fill:#e8f3ff,stroke:#2878b5,color:#111;
    classDef reference fill:#fff3d6,stroke:#ba8612,color:#111;
    classDef output fill:#e6f5e9,stroke:#34804a,color:#111;
    classDef notused fill:#f1f1f1,stroke:#777,color:#333;
    class IN1,IN2,IN3,IN4 input;
    class RF1,RF2,RF3,RF4,RF5 reference;
    class OUT1,OUT2,OUT3 output;
    class X notused;
```