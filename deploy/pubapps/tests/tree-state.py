#!/usr/bin/env python3
"""Print one line per entry of a tree: type, mode, link target or sha256, path. Test helper."""
import hashlib, os, stat, sys
for root in sys.argv[1:]:
    for current, dirs, files in os.walk(root, followlinks=False):
        dirs.sort()
        for name in sorted(dirs + files):
            path = os.path.join(current, name)
            info = os.lstat(path)
            if stat.S_ISLNK(info.st_mode):
                detail = "link " + os.readlink(path)
            elif stat.S_ISDIR(info.st_mode):
                detail = "dir"
            else:
                with open(path, "rb") as stream:
                    detail = "file %o %s" % (stat.S_IMODE(info.st_mode), hashlib.sha256(stream.read()).hexdigest())
            print(detail, os.path.relpath(path, root))
