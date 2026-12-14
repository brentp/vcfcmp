`fixture.echtvar.zip` is built from `anno.vcf` and `anno.json` with echtvar 0.2.5:

    echtvar encode fixture.echtvar.zip anno.json anno.vcf

`clash.echtvar.zip` (an alias that collides with a built-in column) is built the same way:

    echtvar encode clash.echtvar.zip clash.json anno.vcf
