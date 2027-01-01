#!/usr/bin/env python
import math
import re
import sys

usage = '''
python CompareFile.py file1 file2 [accuracy] [-abs 0] [-com_type 1] [-tol value]
                 [-col-tol column abs_tol rel_tol] [-group-sign column]

accuracy    - the accuracy of two float value.
              default value is 8, which means
              pass when the difference of two 
              value is smaller than 1e-8.
-abs        - if compare the absolute value, default is False              
-com_type   - 0: assure the relative difference of two float value is smaller than accuracy
            - 1: assure the absolute difference of two float value is smaller than accuracy
            - Default is 1
-tol        - finite positive comparison tolerance, overriding accuracy
              in either absolute or relative difference mode
-col-tol    - absolute and relative tolerances for a one-based numeric column.
              Repeat for each column that needs its own tolerance.

-group-sign - allow one shared sign for the real values starting at the
              given one-based column, grouped by the first field.

This script is used to compare whether two files are the same.
If compared two strings are different OR the difference 
of two float value is larger than the accuracy threshold, then the 
comparing fails.
When the script is finished, then a followed bash command
:$? can be used to check if the comparing passes, where 
0 means passed and 1 means not passed.
'''

def ReadParam():
    if len(sys.argv) < 3:
        print(usage)
        sys.exit(1)
    file1 = sys.argv[1]
    file2 = sys.argv[2]
    accur = 8
    tolerance = None
    column_tolerances = {}
    group_sign = None
    useAbsoluteVal = False
    compareAbsoluteDiff = True
    argi = 3
    while argi < len(sys.argv):
        if sys.argv[argi] == '-col-tol':
            if argi + 3 >= len(sys.argv):
                sys.exit('Error: -col-tol requires a column, abs_tol and rel_tol.')
            try:
                column = int(sys.argv[argi + 1])
                abs_tol, rel_tol = map(float, sys.argv[argi + 2:argi + 4])
            except ValueError:
                sys.exit('Error: invalid -col-tol arguments.')
            if column < 1 or not all(math.isfinite(tol) and tol >= 0 for tol in (abs_tol, rel_tol)):
                sys.exit('Error: -col-tol requires a positive column and finite nonnegative tolerances.')
            column_tolerances[column - 1] = (abs_tol, rel_tol)
            argi += 3
        elif sys.argv[argi] == '-group-sign':
            argi += 1
            if argi >= len(sys.argv) or not sys.argv[argi].isdigit() or int(sys.argv[argi]) < 2:
                sys.exit('Error: -group-sign needs a starting column after the group key.')
            group_sign = int(sys.argv[argi]) - 1
        elif sys.argv[argi] == '-tol':
            argi += 1
            if argi >= len(sys.argv):
                sys.exit('Error: -tol requires a finite positive number.')
            try:
                tolerance = float(sys.argv[argi])
            except ValueError:
                sys.exit('Error: -tol requires a finite positive number.')
            if not math.isfinite(tolerance) or tolerance <= 0:
                sys.exit('Error: -tol requires a finite positive number.')
        elif sys.argv[argi] == '-abs':
            argi += 1
            useAbsoluteVal = bool(int(sys.argv[argi]))
        elif sys.argv[argi] == '-com_type':
            argi += 1
            compareAbsoluteDiff = bool(int(sys.argv[argi]))
        else:
            accur = int(sys.argv[argi])
        argi += 1
    if group_sign is not None and useAbsoluteVal:
        sys.exit('Error: -abs and -group-sign are mutually exclusive.')
    epsilon = 0.1**accur if tolerance is None else tolerance
    return file1,file2,epsilon,useAbsoluteVal,compareAbsoluteDiff,column_tolerances,group_sign

def is_two_data_diff(data1,data2,epsilon,compareAbsoluteDiff,column_tolerance=None):
    if not math.isfinite(data1) or not math.isfinite(data2):
        return True
    if column_tolerance is not None:
        abs_tol, rel_tol = column_tolerance
        return not math.isclose(data1, data2, abs_tol=abs_tol, rel_tol=rel_tol)
    if compareAbsoluteDiff:
        if abs(data1-data2) > epsilon: return True
    else:
        if abs(data1) < 1e-8 and abs(data2) < 1e-8: return False
        if abs(data1-data2)/max(abs(data1),abs(data2)) > epsilon: return True
    return False

# Per-frame provenance comments carry a runtime-dependent timestamp, so they
# cannot live in reference files. They are dropped before comparison.
PROVENANCE_PREFIXES = (
    "# ABACUS version:",
    "# Written at",
)
INLINE_PROVENANCE_MARKERS = ("# ABACUS version:", "# Written at")

# Older releases wrote bare "Ionic_Step N", compact "STEP: N" or the reversed
# "N     # Ionic_Step"; the unified spelling is "# Ionic_Step N". All of them
# are mapped to one canonical form so old and new reference files compare.
STEP_PATTERNS = (
    re.compile(r"^\s*(?:#\s*)?Ionic_Step\s+(\d+)\s*$"),
    re.compile(r"^\s*STEP:\s*(\d+)\s*$"),
    re.compile(r"^\s*(\d+)\s*#\s*Ionic_Step\s*$"),
)


def strip_provenance(line):
    """Return the comparable content of one line, or None to drop it."""
    if line.strip().startswith(PROVENANCE_PREFIXES):
        return None
    result = line
    for marker in INLINE_PROVENANCE_MARKERS:
        index = result.find(marker)
        if index >= 0:
            result = result[:index]
    return result.rstrip()


def canonical_step(line):
    for pattern in STEP_PATTERNS:
        match = pattern.match(line)
        if match:
            return "Ionic_Step " + match.group(1)
    return line


def normalize_lines(lines):
    normalized = []
    for line in lines:
        stripped = strip_provenance(line)
        if stripped is None:
            continue
        normalized.append(canonical_step(stripped))
    # Remove trailing blanks after provenance comments have been discarded.
    # Interior blank lines still identify missing or shifted data rows.
    while normalized and not normalized[-1].strip():
        normalized.pop()
    return normalized

def ReadFile(file1,lines):
    # Open the path directly instead of pre-checking with os.path.isfile,
    # so that non-regular files such as /dev/fd/<n> pipes produced by bash
    # process substitution <(...) are also accepted.
    try:
        with open(file1) as f1:
            for line in f1.readlines(): lines.append(line)
    except OSError:
        print("Error: can not find file %s" % file1)
        sys.exit(1)

def IsFloat(x):
    try:
        float(x)
        return True
    except:
        return False

def IsComplex(x):
    x = str(x.strip())
    if x == '': return False
    if x[0] == '(' and x[-1] == ')' and len(x.split(',')) == 2:
        realp = x.split(',')[0][1:]
        imagp = x.split(',')[1][:-1]
        try:
            realp = float(realp)
            imagp = float(imagp)
        except:
            return False
    else:
        return False
    return [realp,imagp]

def HasNonFiniteNumber(line):
    for token in line.split():
        complex_value = IsComplex(token)
        if complex_value:
            if not math.isfinite(complex_value[0]) or not math.isfinite(complex_value[1]):
                return True
        elif IsFloat(token) and not math.isfinite(float(token)):
            return True
    return False

def ExitError(iline,line1,line2,jnumber=-1):
    if jnumber < 0:
        print('Compare Error: line %d\n %s:%s %s:%s'%(iline+1,file1,line1,file2,line2))
    else:
        print('Compare Error: line %d, column %d \n %s: %s\n %s: %s'%(iline+1,jnumber+1,file1,line1,file2,line2))
    sys.exit(1)


if __name__ == "__main__":
    file1,file2,epsilon,useAbsoluteVal,compareAbsoluteDiff,column_tolerances,group_sign = ReadParam()
    group_signs = {}
    lines1 = []
    lines2 = []
    ReadFile(file1,lines1)
    ReadFile(file2,lines2)
    lines1 = normalize_lines(lines1)
    lines2 = normalize_lines(lines2)
   
    for i in range(min(len(lines1),len(lines2))):
        if group_sign is None and lines1[i].strip() == lines2[i].strip():
            if HasNonFiniteNumber(lines1[i]): ExitError(i,lines1[i],lines2[i])
            continue
        elif '' in [lines1[i].strip(),lines2[i].strip()]: ExitError(i,lines1[i],lines2[i])
        elif len(lines1[i].split()) != len(lines2[i].split()): ExitError(i,lines1[i],lines2[i])
        else:
            sline1 = lines1[i].split()
            sline2 = lines2[i].split()
            for j in range(len(sline1)):
                tolerance_args = (epsilon, compareAbsoluteDiff, column_tolerances.get(j))
                if group_sign is not None and j >= group_sign:
                    if not IsFloat(sline1[j]) or not IsFloat(sline2[j]):
                        ExitError(i,sline1[j],sline2[j],j)
                    # Near-zero values can match both signs. Keep both until another value resolves the sign.
                    signs = group_signs.setdefault(sline1[0], {1, -1})
                    for sign in tuple(signs):
                        if is_two_data_diff(float(sline1[j]), sign * float(sline2[j]), *tolerance_args):
                            signs.remove(sign)
                    if not signs:
                        ExitError(i,sline1[j],sline2[j],j)
                    continue
                x1 = IsComplex(sline1[j])
                x2 = IsComplex(sline2[j])
                if x1 and x2:
                    if useAbsoluteVal:
                        if is_two_data_diff((x1[0]**2+x1[1]**2)**0.5, (x2[0]**2+x2[1]**2)**0.5, *tolerance_args):
                            ExitError(i,sline1[j],sline2[j],j)
                    else:
                        if is_two_data_diff(x1[0], x2[0], *tolerance_args):
                            ExitError(i,sline1[j],sline2[j],j)
                        if is_two_data_diff(x1[1], x2[1], *tolerance_args):
                            ExitError(i,sline1[j],sline2[j],j)
                elif IsFloat(sline1[j]) and IsFloat(sline2[j]):
                    if useAbsoluteVal:
                        if is_two_data_diff(abs(float(sline1[j])), abs(float(sline2[j])), *tolerance_args):
                            ExitError(i,sline1[j],sline2[j],j)
                    else:
                        if is_two_data_diff(float(sline1[j]), float(sline2[j]), *tolerance_args):
                            ExitError(i,sline1[j],sline2[j],j)
                elif sline1[j] != sline2[j]: ExitError(i,sline1[j],sline2[j],j)

    if len(lines1) != len(lines2):
        i = min(len(lines1),len(lines2))
        line1 = lines1[i] if i < len(lines1) else '<missing>'
        line2 = lines2[i] if i < len(lines2) else '<missing>'
        ExitError(i,line1,line2)
