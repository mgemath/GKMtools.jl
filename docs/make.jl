using Documenter, DocumenterCitations
using GKMtools
using Oscar


bib = CitationBibliography(
    joinpath(@__DIR__, "src", "gkm_references.bib");
    style=:alpha
)

DocMeta.setdocmeta!(GKMtools, :DocTestSetup, :(using Oscar, GKMtools); recursive=true)


pages = [
        "Home" => "index.md",
        "GKM spaces" => [
            "GKM Graphs" => "Generalities/GKM.md",
            "Constructors" => "Generalities/Constructors.md",
            "Properties" => "Generalities/Properties.md",
            "Connections" => "Generalities/Connections.md",
            "Curve Classes" => "Generalities/CurveClasses.md",
            "Drawings" => "Generalities/Drawings.md",
            # "Operators" => "Generalities/Operators.md",
            "Subgraph" => "Generalities/Subgraph.md",
            "Blowup" => "Generalities/Blowup.md",
            "Product" => "Generalities/Product.md",
            "Cohomology" => "Generalities/Cohomology.md",
            "Vector Bundles" => "Generalities/Vectorbundles.md",
            "Seidel Space" => "Generalities/Seidelspace.md",
            # "Orbifolds" => "Generalities/Orbifolds.md",
        ],

        "Gromov--Witten theory & Quantum Cohomology" => ["Gromov--Witten invariants" => "GW/GW.md",
                                                "Quantum Cohomology" => "GW/QH.md",
                                                "Quantum Schubert calculus" => "GW/QuantumSchubert.md"],
        # "Miscellaneous" => "Misc/Misc.md",
        "Examples" => ["Examples/Examples.md",
                       "Examples/GP.md",
                       "Examples/Toric.md",
                       "Examples/lowdimensional.md"],
        "Examples from the Articles" => ["Computations in GW theory" => [
            "BPS Numbers (Table 5.1)" => "Article/BPS.md",
            "Calabi-Yau Edges (Figure 5.2)" => "Article/Fig5_2.md",
            "Twisted Flag Manifold (Figure 5.3 and Theorem 5.13)" => "Article/Twisted_flag.md",
            "Realizability (Section 5.3.1)" => "Article/Realizability.md",
            "Planar Curves (Section 5.4)" => "Article/Planar_curves.md"
        ],
        "Effective GW computations" => "Article/Quantum_Products.md"],
        "References" => "references.md"]

makedocs(
    root = @__DIR__,
    sitename = "GKMtools",
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        collapselevel = 1,
        repolink = "https://github.com/mgemath/GKMtools.jl",
        assets = ["assets/favicon.ico"]
    ),
    modules = [GKMtools],
    warnonly = true,
    pages = pages,
    plugins = [bib],
    doctest = false,
)

# Documenter publishes builds of master to dev/ on the gh-pages branch.
devbranch = "master"
devref = "refs/heads/$devbranch"

# Apply the branch-tip check only to GitHub Actions builds of master.
is_dev_build = get(ENV, "GITHUB_ACTIONS", "") == "true" && get(ENV, "GITHUB_REF", "") == devref

# Check just before deployment so a rerun of an older commit skips publishing.
deploy_current_build = if is_dev_build
    # -C runs Git from the repository root. ls-remote reads the ref from origin,
    # and --exit-code reports a missing ref as an error.
    remote_ref = readchomp(`git -C $(dirname(@__DIR__)) ls-remote --exit-code origin $devref`)
    # Git prints the remote commit SHA first, followed by the ref name.
    ENV["GITHUB_SHA"] == first(split(remote_ref))
else
    # Let Documenter decide whether other runs should deploy.
    true
end

if deploy_current_build
    deploydocs(
        repo = "github.com/mgemath/GKMtools.jl.git",
        devbranch = devbranch,
        devurl = "dev",      # the URL for the development branch
        versions = ["stable" => "v^", "v#.#", "dev" => "dev"]
    )
else
    @info "Skipping dev deployment because the build is no longer at the tip of $devbranch."
end
