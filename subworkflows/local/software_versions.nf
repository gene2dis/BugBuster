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
    one block per process.

    A topic tuple mixed into ch_versions by mistake (a module's
    `.out.versions_<tool>` after an nf-core update) is handled as a tuple, not
    read as a file; the topic reports it too, and unique() drops the copy. A
    multi-line version string is joined into one line to keep the file
    line-based.

    Every block goes through versionsYaml() (roadmap Phase 31, RF3), which
    writes it in the file's one format: process keys at column 0, each
    'tool: version' line indented by 4 (whatever the module's heredoc left),
    a line that continues a version joined to it, and other junk kept only as
    a YAML comment. A value that would break the YAML is double-quoted, so a
    version read from a database file or free text cannot make the file
    unreadable (HUMANN's humann_db, the DB_VERSION line "v4_alpha-full:
    HUMAnN ...", did). Safe values, process keys and line order are unchanged.
----------------------------------------------------------------------------------------
*/

// A version value as a YAML scalar: double-quoted when, written plain, it
// would break the file or the mapping (a ': ' or ' #' inside, a trailing ':',
// a tab or another control character, a leading indicator character such as
// '*' or '['); kept as it is otherwise. A plain value can still load as
// another type in a YAML reader (1.20 as the number 1.2, true, null): the
// file's own reader, parse_versions in bin/summary_common.py, reads text.
// A value already written as a well-formed quoted scalar (only YAML's
// escapes inside "...") is kept
def yamlVersionValue(String value) {
    def v = value.trim()
    def escape = /\\(?:[0abtnvfre "\/\\N_LP\t]|x[0-9A-Fa-f]{2}|u[0-9A-Fa-f]{4}|U[0-9A-Fa-f]{8})/
    def double_quoted = '"(?:[^"\\\\\\x00-\\x08\\x0A-\\x1F\\x7F]|' + escape + ')*"'
    if (v.isEmpty() || v ==~ double_quoted || v ==~ /'(?:[^'\x00-\x08\x0A-\x1F\x7F]|'')*'/) {
        return v
    }
    def unsafe = v ==~ /[-?:,\[\]{}#&*!|>'"%@`].*/ || v.contains(': ') || v.contains(' #') || v.endsWith(':') || v =~ /[\x00-\x1F\x7F]/
    if (!unsafe) {
        return v
    }
    return '"' + v.replace('\\', '\\\\').replace('"', '\\"').replaceAll(/[\x00-\x08\x0A-\x1F\x7F]/, ' ') + '"'
}

// A versions.yml text in the file's one format: process lines ("PROCESS":)
// as they are, each 'tool: version' line (a quoted tool key too) as
// '    tool: <yamlVersionValue>'. A line that is neither (a multi-line
// version's continuation, a broken heredoc's junk) is joined to the version
// above it; with no version above it (right after a process line), it is
// kept as a YAML comment. Blank lines are dropped
def versionsYaml(String text) {
    def lines = []
    text.readLines().each { raw ->
        def line = raw.replaceAll(/\s+$/, '')
        def tool = line =~ /^\s+([^\s:"]+|"[^"]+"):(?:\s+(.*))?$/
        if (line.trim().isEmpty()) {
            return
        }
        if (line ==~ /\s*"[^"]+":/ || line ==~ /[^\s"#].*:/) {
            lines << [ kind: 'process', text: line.trim() ]
        }
        else if (tool.matches()) {
            lines << [ kind: 'tool', text: tool.group(1), value: (tool.group(2) ?: '').trim() ]
        }
        else if (lines && lines[-1].kind == 'tool') {
            lines[-1].value = (lines[-1].value + ' ' + line.trim()).trim()
        }
        else {
            lines << [ kind: 'comment', text: line.trim().replaceAll(/^#\s*/, '').replaceAll(/[\x00-\x08\x0A-\x1F\x7F]/, ' ') ]
        }
    }
    return lines.collect { l ->
        l.kind == 'process' ? l.text
            : l.kind == 'comment' ? "    # ${l.text}"
            : (l.value ? "    ${l.text}: ${yamlVersionValue(l.value)}" : "    ${l.text}:")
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
