from __future__ import annotations

from admixture_tool.gui.population_configurations import (
    DEFAULT_POPULATION_CONFIG_PATH,
    load_population_configurations,
)


def test_load_population_configurations_reads_builtin_xml_presets() -> None:
    configurations = load_population_configurations(DEFAULT_POPULATION_CONFIG_PATH)

    assert [configuration.name for configuration in configurations] == [
        "Modern West Euro Best Fit",
        "German Ancient",
        "Modern West Euro",
        "Modern West German HO",
        "Modern West German HO v2",
        "v3_bronze_west_europe",
        "v3_early_medieval_north_sea",
        "v4_diverse_europe",
    ]
    assert configurations[0].rotate_sources is False
    assert configurations[0].sources == (
        "Turkey_Marmara_Barcin_N.SG",
        "Russia_MLBA_Sintashta.AG",
        "Luxembourg_Mesolithic.DG",
    )
    assert configurations[1].rotate_sources is False
    assert configurations[1].sources == (
        "Germany_EN_LBK.AG",
        "Russia_Samara_EBA_Yamnaya.AG",
        "Serbia_IronGates_Mesolithic.AG",
    )
    assert configurations[2].rotate_sources is True
    assert configurations[2].rotation_source_groups == (
        (
            "Germany_EN_LBK.AG",
            "Turkey_Marmara_Barcin_N.AG",
            "Turkey_Marmara_Barcin_N.SG",
            "Spain_EN.AG",
        ),
        (
            "Russia_Samara_EBA_Yamnaya.AG",
            "Russia_Afanasievo.AG",
            "Russia_MLBA_Sintashta.AG",
        ),
        (
            "Serbia_IronGates_Mesolithic.AG",
            "Luxembourg_Mesolithic.DG",
            "Italy_Epigravettian.AG.BY.AA",
        ),
    )
    assert configurations[3].rotate_sources is True
    assert configurations[3].sources == (
        "English.HO",
        "French.HO",
        "Orcadian.HO",
        "Norwegian.HO",
        "Basque.HO",
        "Italian_North.HO",
        "Czech.HO",
        "Hungarian.HO",
    )
    assert configurations[3].rotation_source_groups == (
        (
            "English.HO",
            "French.HO",
            "Orcadian.HO",
            "Norwegian.HO",
        ),
        (
            "Basque.HO",
            "Italian_North.HO",
        ),
        (
            "Czech.HO",
            "Hungarian.HO",
        ),
    )
    assert configurations[4].rotate_sources is True
    assert configurations[4].sources == (
        "French.HO",
        "English.HO",
        "Scottish.HO",
        "Orcadian.HO",
        "Norwegian.HO",
        "Icelandic.HO",
        "Basque.HO",
        "Spanish_North.HO",
        "Italian_North.HO",
    )
    assert configurations[4].rotation_source_groups == (
        (
            "French.HO",
            "English.HO",
            "Scottish.HO",
            "Orcadian.HO",
            "Norwegian.HO",
            "Icelandic.HO",
        ),
        (
            "Basque.HO",
            "Spanish_North.HO",
        ),
        ("Italian_North.HO",),
    )
    assert configurations[5].sources == (
        "Germany_EN_LBK.AG",
        "France_MN.AG",
        "Spain_MLN.AG",
        "Germany_BellBeaker.AG",
        "Netherlands_LNB_BellBeaker.AG",
        "England_BellBeaker.AG",
        "Germany_EBA_Unetice.AG",
        "Netherlands_MBA.AG",
        "England_MBA.AG",
        "Switzerland_EBA_2.AG",
    )
    assert configurations[6].sources == (
        "Germany_EarlyMedieval_Saxon.AG",
        "Netherlands_Groningen_Medieval_Saxon.AG",
        "Netherlands_Friesland_Medieval_Saxon.AG",
        "England_EarlyMedieval_Saxon.AG",
        "England_Saxon.AG",
        "England_Viking.SG",
        "Scotland_Viking.SG",
        "Germany_Hallstat_IronAge.AG",
        "England_MIA_LIA.AG",
        "Netherlands_MIA_LIA.AG",
    )
    assert configurations[7].sources == (
        "Sweden_Viking.SG",
        "Denmark_Viking.SG",
        "Norway_Viking.SG",
        "England_MIA_LIA.AG",
        "France_GrandEst_IA2.AG",
        "Germany_Hallstat_IronAge.AG",
        "Germany_AltInden_EarlyMedieval_Saxon.AG",
        "Czechia_IA_LaTene.AG",
        "Hungary_IA_LaTene.AG",
        "Poland_Kowalewko_Wielbark_IA.SG",
        "Spain_IA.AG",
        "Italy_Tuscany_Grosseto_Etruscan.AG",
        "Greece_Crete_Chania_LBA.AG",
    )
