from pyHepMC3 import HepMC3 as hm
from pyHepMC3.rootIO import HepMC3 as hmrootIO
import argparse
import os
import sys

import ROOT

# Parse arguments
parser = argparse.ArgumentParser(description='Train a regression model for the Tagger.')
parser.add_argument('--outFile', type=str, default="temp.hepmc3.tree.root", help='Path to the output file')
parser.add_argument('--inFile', type=str, nargs='+', help='Path to the input files')
parser.add_argument('--maxEvents', type=int, default=-1, help='Maximum number of events to process')

args = parser.parse_args()

input_file = args.inFile[0]   # Change to your input file
output_file = args.outFile
max_events = args.maxEvents

# Initialize reader and writer
reader = hm.deduce_reader(input_file)
if not reader:
    print(f"Error: Could not open input file {input_file}", file=sys.stderr)
    sys.exit(1)
writer = hmrootIO.WriterRootTree(output_file)
if writer.failed():
    print(f"Error: Could not create output file {output_file}", file=sys.stderr)
    sys.exit(1)

event = hm.GenEvent()
event_number = 0
events_written = 0
while not reader.failed() and (max_events < 0 or event_number < max_events):
    reader.read_event(event)
    for p in list(event.particles()):
        if p.pid() != 11:
            event.remove_particle(p)
    # Only write events that still have electrons
    if any(p.pid() == 11 for p in event.particles()):
        writer.write_event(event)
        events_written += 1
    event.clear()
    event_number += 1

reader.close()
writer.close()

# WriterRootTree::failed() only reports whether the TFile is open, so write
# errors (e.g. disk full) go unnoticed. Reopen the output and verify it instead.
f = ROOT.TFile.Open(output_file)
ok = bool(f) and not f.IsZombie() and not f.TestBit(ROOT.TFile.kRecovered)
tree = f.Get("hepmc3_tree") if ok else None
entries = tree.GetEntries() if tree else -1
if f:
    f.Close()
if entries != events_written:
    print(f"Error: {output_file} is corrupt or incomplete: {entries} of {events_written} events (disk full?)", file=sys.stderr)
    if os.path.exists(output_file):
        os.remove(output_file)
    sys.exit(1)
print(f"Filtered file written to {output_file} ({events_written} events)")
