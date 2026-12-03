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
    writes it in the file's one format: process keys as they are, each
    'tool: version' line indented by 4 (whatever the module's heredoc left),
    blank lines dropped, and any other line (a heredoc's junk, a version's
    second line) kept only as a YAML comment, so YAML readers and
    parse_versions in bin/summary_common.py see the same versions. A value
    that would break the YAML is double-quoted, so a version read from a
    database file or free text cannot make the file unreadable (HUMANN's
    humann_db, the DB_VERSION line "v4_alpha-full: HUMAnN ...", did). Safe
    values, process keys and line order are unchanged.
----------------------------------------------------------------------------------------
*/

// Characters YAML does not allow in a document (C0 and C1 controls except
// tab, LF, CR and NEL; surrogates; U+FFFE, U+FFFF), and the same with tab,
// LF, CR and NEL: what a quoted scalar or a comment cannot hold as written
def yamlBadChars() {
    return /[\x00-\x08\x0A-\x1F\x7F-\x9F\x{D800}-\x{DFFF}\x{FFFE}\x{FFFF}]/
}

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
    def double_quoted = '"(?:[^"\\\\\\x00-\\x08\\x0A-\\x1F\\x7F-\\x9F\\x{D800}-\\x{DFFF}\\x{FFFE}\\x{FFFF}]|' + escape + ')*"'
    if (v.isEmpty() || v ==~ double_quoted || v ==~ /'(?:[^'\x00-\x08\x0A-\x1F\x7F-\x9F\x{D800}-\x{DFFF}\x{FFFE}\x{FFFF}]|'')*'/) {
        return v
    }
    def unsafe = v ==~ /[-?:,\[\]{}#&*!|>'"%@`].*/ || v.contains(': ') || v.contains(' #') || v.endsWith(':') || v.contains('\t') || v =~ yamlBadChars()
    if (!unsafe) {
        return v
    }
    return '"' + v.replace('\\', '\\\\').replace('"', '\\"').replaceAll(yamlBadChars(), ' ') + '"'
}

// A versions.yml text in the file's one format: process lines ("PROCESS":)
// as they are, each 'tool: version' line (a quoted tool key too) as
// '    tool: <yamlVersionValue>'. An indented quoted key with no value is a
// tool when it is indented deeper than the process line above it. Any other
// line is kept as a YAML comment ('    # ...'), not joined to the version
// above: parse_versions never read such lines, so the summary's versions
// stay as they were. Blank lines are dropped
def versionsYaml(String text) {
    def lines = []
    def process_indent = -1
    text.readLines().each { raw ->
        def line = raw.replaceAll(/\s+$/, '')
        if (line.trim().isEmpty()) {
            return
        }
        def indent = line.length() - line.replaceAll(/^\s+/, '').length()
        def tool = line =~ /^\s+([^\s:"]+|"[^"]+"):(?:\s+(.*))?$/
        def quoted_key = line ==~ /\s*"[^"]+":/
        if ((quoted_key && (process_indent < 0 || indent <= process_indent)) || line ==~ /[^\s"#].*:/) {
            lines << [ kind: 'process', text: line.trim() ]
            process_indent = indent
        }
        else if (tool.matches()) {
            lines << [ kind: 'tool', text: tool.group(1), value: (tool.group(2) ?: '').trim() ]
        }
        else {
            lines << [ kind: 'comment', text: line.trim().replaceAll(/^#\s*/, '').replaceAll(yamlBadChars(), ' ').replace('\t', ' ') ]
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
