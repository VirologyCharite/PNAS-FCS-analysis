import sys
from ete4 import Tree

ids = set()

with open(sys.argv[1]) as fp:
    for line in fp:
        ids.add(line.strip())

# with open(sys.argv[2]) as fp:
#     for line in fp:
#         id_ = line.split("\n", maxsplit=1)[0]
#         if id_ in ids:
#             print(id_)

print("Examining leaves.")
tree = Tree(sys.argv[3], parser=1)
for leaf in tree.leaves():
    if leaf.name in ids:
        print(leaf.name)
