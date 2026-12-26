"""Run from this directory or from the repository root. Standard library only."""
import json

import examples
import extrema
import records


if __name__ == '__main__':
    print(json.dumps({'classification': extrema.run(), 'orbits': extrema.orbit_test(),
                      'records': records.run(), **examples.run()},
                     indent=2, sort_keys=True))
