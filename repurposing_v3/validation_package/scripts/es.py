import sys,re
print(','.join(re.findall(r'<Id>(\d+)</Id>',open(sys.argv[1]).read())))
