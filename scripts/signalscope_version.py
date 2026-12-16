"""signalscope_version.py - the SignalScope version, kept in one place.

Read by the Snakefile (rules/interpretation.smk) for the report header and footer, and imported by
the scripts that write their version into their output, so every part of a report shows the same
version."""
VERSION = "1.11.0"
