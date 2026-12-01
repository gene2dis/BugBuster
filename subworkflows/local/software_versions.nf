/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SOFTWARE_VERSIONS: pipeline_info/software_versions.yml
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Two sources, one file in one format:
    - versions.yml files, written by local modules (and nf-core modules still
      on the old interface);
    - [process, tool, version] tuples from channel.topic('versions'), which
      current nf-core modules emit instead of a file (one tuple per tool).
    Each tuple becomes the text a local module writes,
    "PROCESS":\n    tool: version\n, with the tools of one process in one
    block, so RESULTS_SUMMARY reads the file as before.

    Per-sample tasks of one process write byte-identical versions.yml files
    (and emit identical tuples), so content-level unique() collapses them to
    one block per process. Nextflow already strips the script's indentation,
    so the files are not indented. stripIndent() is Java's (JDK 15+): it
    trims trailing whitespace on each line, but it counts the empty line
    after the final newline, so it removes no indentation from a file ending
    in a newline (a broken heredoc, e.g. the removed KARGVA's, stays indented;
    parse_versions in bin/summary_common.py copes with it).

    A topic tuple mixed into ch_versions by mistake (a module's
    `.out.versions_<tool>` after an nf-core update) is handled as a tuple, not
    read as a file; the topic reports it too, and unique() drops the copy. A
    multi-line version string is joined into one line to keep the file
    line-based.

    Every block goes through versionsYaml() (roadmap Phase 31, RF3): a value
    that is not a safe plain YAML scalar is double-quoted, so a version read
    from a database file or free text cannot break the file (HUMANN's
    humann_db, the DB_VERSION line "v4_alpha-full: HUMAnN ...", made it
    invalid YAML). Safe values, process keys and line order are unchanged.
----------------------------------------------------------------------------------------
*/

// A version value as a YAML scalar: kept as it is when YAML reads it back as
// the same text, double-quoted otherwise (a ': ' or ' #' inside, a trailing
// ':', a tab, or a leading indicator character such as '*' or '['). A value
// already written as a well-formed quoted scalar is kept
def yamlVersionValue(String value) {
    def v = value.trim()
    if (v.isEmpty() || v ==~ /"(?:[^"\\]|\\.)*"/ || v ==~ /'(?:[^']|'')*'/) {
        return v
    }
    def unsafe = v ==~ /[-?:,\[\]{}#&*!|>'"%@`].*/ || v.contains(': ') || v.contains(' #') || v.contains('\t') || v.endsWith(':')
    if (!unsafe) {
        return v
    }
    return '"' + v.replace('\\', '\\\\').replace('"', '\\"').replaceAll(/[\x00-\x08\x0A-\x1F\x7F]/, ' ') + '"'
}

// A versions.yml text in the file's one format: process lines ("PROCESS":)
// as they are, each 'tool: version' line as '    tool: <yamlVersionValue>'.
// A line that is neither (a multi-line version's continuation, a broken
// heredoc's junk) is joined to the version above it, blank lines dropped
def versionsYaml(String text) {
    def lines = []
    text.readLines().each { raw ->
        def line = raw.replaceAll(/\s+$/, '')
        def tool = line =~ /^\s+([^\s:"]+):(?:\s+(.*))?$/
        if (line.trim().isEmpty()) {
            return
        }
        if (line ==~ /\s*"[^"]+":/ || line ==~ /[^\s"].*:/) {
            lines << [ line.trim(), null ]
        }
        else if (tool.matches()) {
            lines << [ tool.group(1), (tool.group(2) ?: '').trim() ]
        }
        else if (lines && lines[-1][1] != null) {
            lines[-1][1] = (lines[-1][1] + ' ' + line.trim()).trim()
        }
        else {
            lines << [ line.trim(), null ]
        }
    }
    return lines.collect { key, value ->
        value == null ? key : (value ? "    ${key}: ${yamlVersionValue(value)}" : "    ${key}:")
    }.join('\n') + '\n'
}

workflow SOFTWARE_VERSIONS {

    take:
    ch_versions_yml     // channel: versions.yml files (a stray [ process, tool, version ] tuple is accepted)
    ch_topic_versions   // channel: [ process, tool, version ], e.g. channel.topic('versions')

    main:
    ch_versions_in = ch_versions_yml
        .branch { v ->
            tuple: v instanceof List
            file: true
        }

    ch_topic_yml = ch_topic_versions
        .mix( ch_versions_in.tuple )
        .map { name, tool, version ->
            [ name.toString(), "    ${tool}: ${yamlVersionValue(version.toString().trim().replaceAll(/\s*\n\s*/, ' '))}".toString() ]
        }
        .unique()
        .groupTuple()
        .map { name, tools -> ( "\"${name}\":\n" + tools.sort().join('\n') + '\n' ).toString() }

    emit:
    // channel: software_versions.yml (the one emit, unnamed: SOFTWARE_VERSIONS.out)
    ch_versions_in.file
        .map { yml -> versionsYaml(yml.text) }
        .mix( ch_topic_yml )
        .mix( channel.of(
            ( "\"${workflow.manifest.name}\":\n" +
              "    pipeline: ${workflow.manifest.version}\n" +
              "    nextflow: ${nextflow.version}\n" ).toString()
        ) )
        .unique()
        .collectFile(
            name: 'software_versions.yml',
            storeDir: "${params.output}/pipeline_info",
            sort: true,
            newLine: false
        )
}
