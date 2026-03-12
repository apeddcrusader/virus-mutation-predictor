        # virus-mutation-predictor

        Lightweight mutation effect scorer using amino acid properties and region annotations

        ## Why this exists

        Predicting mutation effects is critical for understanding viral evolution and drug resistance. This tool provides a transparent, interpretable baseline scorer using amino acid physicochemical properties, BLOSUM62 substitution scores, and functional region annotations.

        ## Features

        - Mutation string parser (e.g., 'HA:K145N')
- BLOSUM62-based substitution scoring
- Amino acid property change analysis (charge, size, hydrophobicity)
- Functional region weighting (active site, binding, antigenic)
- Batch scoring with CSV/JSON output

        ## Install

        ```bash
        pip install -e ".[dev]"
        ```

        ## Quickstart

        ```bash
        python -m mutation_scorer --help
        python -m mutation_scorer.cli score --mutation "HA:K145N" --region antigenic_site
        ```

        ## Demo data

        Sample data is provided in `demo_data/` for immediate testing without external dependencies.

        ## Limitations

        - Not intended for clinical use
- Uses lightweight heuristics and demo data
- Not a substitute for expert biological interpretation

        ## Roadmap

        - Add more comprehensive test datasets
- Optional LLM integration for enhanced analysis
- Performance benchmarking and optimization

        ## License

        MIT
