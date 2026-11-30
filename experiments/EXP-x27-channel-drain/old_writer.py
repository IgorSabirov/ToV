"""Sole producer on the old anonymous pipe; the held copy lives in this process."""
import json
import os
import sys


def main():
    fd = int(sys.argv[1])
    sealed = False
    held = b""
    for line in sys.stdin:
        op, *args = json.loads(line)
        if op == "send":
            if sealed:
                result = "sealed"
            else:
                packet, retain = args
                data = packet.encode("ascii")
                assert len(data) == 2 and os.write(fd, data) == 2
                if retain:
                    assert not held
                    held = data
                result = "captured" if retain else "sent"
        elif op == "seal":
            sealed = True
            result = "sealed"
        elif op == "release":
            assert sealed and held and os.write(fd, held) == 2
            held = b""
            result = "released"
        elif op == "finish":
            assert sealed
            if held:
                assert os.write(fd, held) == 2
            os.close(fd)
            print(json.dumps("flushed" if held else "closed"), flush=True)
            return
        else:
            raise ValueError(op)
        print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
