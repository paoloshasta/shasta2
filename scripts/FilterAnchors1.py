#!/usr/bin/python3

import shasta2

shasta2.openPerformanceLog("Python-performance.log")
assembler = shasta2.Assembler()
assembler.accessReadSummaries()
assembler.accessAnchors(True)
assembler.accessJourneys()
assembler.filterAnchors1()

