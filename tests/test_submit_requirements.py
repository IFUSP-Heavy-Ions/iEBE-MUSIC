#!/usr/bin/env python3
"""Check of the clauses the OSG generator adds to a job's Requirements
(-exclude_hosts, -exclude_sites): what they say, and that a name which could
break out of the expression is refused.
Run: python3 tests/test_submit_requirements.py"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "Cluster_supports", "OSG"))
import generate_submission_script as g

assert g.exclude_hosts_clause("") == "" == g.exclude_sites_clause("")
assert g.exclude_hosts_clause("uct2-c590.mwt2.org") == (
    ' && (TARGET.Machine =!= "uct2-c590.mwt2.org")')
assert g.exclude_sites_clause(" ORU-Titan-CE2 ,MWT2,") == (
    ' && (TARGET.GLIDEIN_ResourceName =!= "ORU-Titan-CE2")'
    ' && (TARGET.GLIDEIN_ResourceName =!= "MWT2")')
for clause in (g.exclude_hosts_clause, g.exclude_sites_clause):
    for bad in ('a"b', "a b", "a)||(true", "a;b"):
        try:
            clause(bad)
        except ValueError:
            continue
        raise AssertionError("accepted %r" % bad)
print("ok")
