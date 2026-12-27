using SciMLTesting, DiffEqBayes, Test
using JET

run_qa(
    DiffEqBayes;
    ei_kwargs = (;
        all_qualified_accesses_are_public = (;
            # External API that upstream has yet to declare public.
            ignore = (
                :StanTarget,             # Symbolics build-target type
                :Tunable,                # SciMLStructures core API, not yet `public`
                :canonicalize,           # SciMLStructures core API, not yet `public`
                :isscimlstructure,       # SciMLStructures core API, not yet `public`
            ),
        ),
    ),
    ei_broken = ()
)
