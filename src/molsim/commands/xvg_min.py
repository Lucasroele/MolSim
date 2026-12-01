import sys
import os
import argparse

from molsim.parsers.xvgParser import XvgParser
from molsim.utils.files import getFileNames


# CLI registration as subcommand
def register(subparsers):
    parser = subparsers.add_parser('xvg_min',
                                   help='Print the smallest and largest numbers in each column of a .xvg file')
    parser = addArguments(parser)
    parser.set_defaults(func=main)


def parseArguments():
    parser = argparse.ArgumentParser(prog='xvg_min.py',
                                     description='Print the smallest and largest numbers in each column of a .xvg file',
                                     epilog='Written by Lucas Roeleveld')
    parser = addArguments(parser)
    args = parser.parse_args()
    return args


def addArguments(parser):
    parser.add_argument('filename1',
                        nargs='?',
                        default=None,
                        help='the .xvg file.')           # positional argument
    parser.add_argument('-o',
                        '--output',
                        type=str,
                        help='append the output to a file instead of the terminal.')
    parser.add_argument('-all',
                        '--all',
                        action='store_true',
                        help='do min/max for all .xvg files in the current directory instead of just one.')
    return parser


def validateArguments(args):
    if args.filename1 is None:
        args.filename1 = getFileNames(".xvg")
        if not args.filename1:
            sys.exit("Error: " + "No .xvg files found in the current directory.")
        if not args.all:
            args.filename1 = [args.filename1[0]]
    else:
        if not os.path.isfile(args.filename1):
            sys.exit("Error: " + f"File {args.filename1} does not exist.")
        if not args.filename1.endswith(".xvg"):
            sys.exit("Error: " + f"File {args.filename1} is not a .xvg file.")
    return args


def main(args):
    args = validateArguments(args)
    xvgObj = XvgParser(args.filename1)
    
    # get min and max for each column in each file
    minmax = {}
    for index, filename in enumerate(xvgObj.filenames):
        minmax[filename] = []
        for i, row in enumerate(xvgObj.data[index]):
            minmax[filename].append([])
            minmax[filename][i].append(min(row))
            minmax[filename][i].append(max(row))

    # min and max of what? 
    headers = {}
    for i, f in enumerate(xvgObj.filenames):
        headers[f] = []
        if len(minmax[f]) == 2 and 'xaxis' in xvgObj.metadata[i] and 'yaxis' in xvgObj.metadata[i]:
            headers[f] = [xvgObj.metadata[i]['xaxis'], xvgObj.metadata[i]['yaxis']]
        # check if there are column names in the metadata, if so, use those as headers
        elif len(xvgObj.metadata[index]['columns']) > 0:
            headers[f] = xvgObj.metadata[index]['columns']
        else:
            headers[f] = [f"Column {i+1}" for i in range(len(minmax[f]))]

    # output to file
    if args.output is not None:
        if os.path.exists(args.output):
            writemode = 'a'
        else:
            writemode = 'w'
        with open(args.output, writemode) as file:
            for (filename, data), h in zip(minmax.items(), headers):
                file.write(f"\nFetched from {filename}:\n")
                for i, row in enumerate(data):
                    file.write(f"{h[filename][i]}:\n")
                    file.write(f"\tmin: {minmax[filename][i][0]:.3e}\n")
                    file.write(f"\tmax: {minmax[filename][i][1]:.3e}\n")
    # output to terminal
    else:
        for (filename, data), h in zip(minmax.items(), headers):
            print(f"\nFetched from {filename}:")
            for i, row in enumerate(data):
                print(f"{headers[filename][i]}:")
                print(f"\tmin: {minmax[filename][i][0]:.3e} ({minmax[filename][i][0]:g})")
                print(f"\tmax: {minmax[filename][i][1]:.3e} ({minmax[filename][i][1]:g})\n")

if __name__ == "__main__":
    args = parseArguments()
    main(args)
