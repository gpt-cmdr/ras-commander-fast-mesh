"""Installed-wheel smoke test for the `ras-commander-fast-mesh` engine.

Packaging check, not mesh qualification: it exercises the executable that the wheel
installed, the way RAS Commander will (subprocess, argument list, JSON contract).

    python -m pip install --no-index --no-deps --find-links dist ras-commander-fast-mesh
    python -I tools/smoke_engine_wheel.py [--geometry <project.g##>]

Checks the engine version, capabilities, typed errors, dry-run and written mesh
manifests, and standalone face-centric output. `--geometry` adds a `mesh --out-dir`
run on a real HEC-RAS geometry using a copy of its project folder.
Standard library only; no HEC-RAS needed.
"""

from __future__ import annotations

import argparse
import base64
import hashlib
import importlib.metadata
import json
import os
import re
import shutil
import subprocess
import sys
import sysconfig
import tempfile
import zlib
from pathlib import Path

DIST = "ras-commander-fast-mesh"
EXE = DIST + (".exe" if os.name == "nt" else "")
HEC_EXACT = ("hec701-exact", "Official equivalent: HEC-RAS 7.0.1", True)
HEC702_EXACT = ("hec702-exact", "Official equivalent: HEC-RAS 7.0.2", True)
RAS2025_EXACT = ("ras2025-exact", "Official equivalent: RAS2025 (build 0.1.0.5048)", True)
REPAIR_LABEL = "HEC-RAS 7.0.1 equivalent from RAS Commander-repaired inputs"
RASCMDR_7X_LABEL = "RAS2025-type mesh for HEC-RAS 7.x, not an official equivalent"
REPAIR_OPTIONS = (
    ("--repair",),
    ("--repair-max-iterations", "8"),
    ("--repair-seed-budget", "64"),
    ("--repair-midpoint-rounds", "5"),
    ("--repair-polygon-budget", "32"),
)
CONCEPTUAL = Path(__file__).resolve().parents[1] / "examples/face_centric/ras2025/tri_square.json"

# These small HDF5 fixtures use US Customary units and one "Interior" row
# under Geometry/2D Flow Area Refinement Regions. Both contain the five
# closed polygon coordinates (20,20), (40,20), (40,40), (20,40), (20,20).
# Only the complete fixture contains Polygon Info (one int32 row [0,5,0,0]).
# Encoding the fixtures keeps the installed-wheel check standard-library only.
REGION_HDF_COMPLETE = (
    b"eJztWc1u2kAQXtshdQhURFHTKFHaPfbSKEWo5VZogJIeUgRJ1WOotEksYbuyjQq3HOkb9MiRx+iRx+CYY96A2t4dyG"
    b"5jSCBSk7IfUoYZz3h/+Dw7nvwsF0rJ+FYcBdB1tIRS6DqGDB3M63D9hEmFyQ6TPRXsy+G1TWZPsftjjepfmf2oWiwG"
    b"3kMBME52mUodSSwiysV8JZDAF+BTX+X9PhLbJJ7TBh14mZtxXOArDNhl9gTKsvsnfU7q6NgyPBfX2q5HzMC+rgQ+4/"
    b"GPa3i/6Xq2WadzU8LPeB1rbJwuey5+x6ic9lzk6JOLXs24PonHDfG5yDI5iPF+6QIuNewfOO+QOq6SU8MiJrE8/+uZ"
    b"YVsud91FY97iiHFrh58LAYMhH7cYbyFO5LHEzYjKA70nVO+vUDktD/xKUAn3kVgsROWByxXeL+95jvGt6RGX6hW70T"
    b"6zLVyxDctzx/qBdWoH12+XB9RRHrhgvIU4kcdwTnU3eb8+0y+3pi71v4SCYnQvFNDphiiKgq6ZR1Lzf+Hg+4aCwoxx"
    b"WDfJbcZZZ/4x/xcL4lVVDW+ps/E0ZZCknikh8vyuS5oLlFfaiFed1cn+wKurjcl+kB8Hz+aY3CPCgeURx7Ad3prJ8b"
    b"IQoUfZ+Xh5xEtISEhISDws/F1X0kpJoWXf6OyGNpqoa37FFHiu4fesFsuhzCrKDDXwj6ojr1gdWRFm1LqHVc2OafsB"
    b"9fXSyJ/XNb8uDmwpHWw4/Bu9D7mnNFKspy/mX8w9APoNYt9+3N+Mh/3NktEg+Kj9HV4y4D0C9qdc3H9dzdcw9F8TrO"
    b"MK/dEw/gtxXMO2IP75DfHvdvd23+BPTYvg9F76bWR/RHxfnNYfwS+olP8/WEyI/RHMpL7N+32waX4S+yTA0yy6G6L4"
    b"22Hj9naopPxFkfyVWGyI/IU81t/h/YCn4qk7K6C/B6fX+cvJ/jCvk21+PiLfFw0Pp7/XwtTz3/b3IM8C/gAi2+03"
)
REGION_HDF_PARTIAL = (
    b"eJztWTFzEkEU3r2TSAjMkMmYKBN1SxszyDBKJxhAtIgMJE5KcWaT3AzcOXfHCJ1l7CxTpsxPSGmZn2BJaZnSDu9u3w"
    b"u5NRcI6pjIfhTv3ru3+/bg23dvH59r5WoqkUkQH/E4uUXS5DyGgN7DsI7334GkIPdBHmlonwvu3QV7GuZnutC3wb7Z"
    b"qFR876EEjFOYEzJOFGYRtUqp7kvkC/LpRAv7veRWh7t2H3XkZXHKuMjX02WhH4I9SQowf8rjZJxsmYbrsGbfcXnHty"
    b"9R32cUf6vJ1ruOa3VaYm00+IyeYxHiHMK++BoTcty+KIqdSx5N+XwKNxvyviiAHMTCfrkyq7atj6xk8xZr8B3D5B1u"
    b"ut7lrmGZTui+Q0a8ZRFxmxtvyj6DMR/3gLc4TuaxwsWIygNHt4V+Mi/kuDxwkBQS51GYLch5AN8H3+fDfiXXtY33XZ"
    b"c7Qq9b7f6uZbK6ZZiuM9q/2QnjijygneWBT8BbnEfmMa7ry0rY7xj0b/cmDPyfgZKY+C4o6mInU0rJOfOZ1L1M718v"
    b"UxJkjI1Wh08SZwn8Y94v5o/XNC2YMg7xdDpICc+0NHLvqo/0W5B5tb9wuT/mvcGdv7mqm4dXpsttw7LD1nwxLMsRep"
    b"RdHq+goKCgoKBwnfBrXSkqcCrKPoLHc2yjybruVVa+5yJ7DrVYkeQXSH6oo39UHXkKdWRdWlHvDzzV9MDztdynHvXz"
    b"EkE/r2q0Odvsf8CiGutmrL9rlfXHjVKTYb8xCR1G7AcG499y2zEsE8evXDD+2Vp27Ql73TU5y2VzTyP7AfL5aFw/IH"
    b"1fSNUvn03I/QAG8od0vn5hif0o9wWQpwVyNUTxt5cR+sGqkIK/JJK/CrMNmb+Yx45Xw37IU/ktMy2w74Ddj+0Hl/vj"
    b"uuqZ8Hpkvs8ark8/aw/+uf63/SzMs4ifK7Tmpg=="
)

# Variants of REGION_HDF_COMPLETE with a genuine absence, group or dataset links,
# and a scalar at /Geometry. The external link targets complete-regions.hdf.
# The working soft link targets /OtherRegions in its own file.
REGION_HDF_LINK_CASES = {
    "absent": (
        b"eJztWTFv00AUPtukdUMiBVUNEBW4kYUqRKhkTGgSUoYSNS1iJEgHWEpsZDui2RjLxsiYsWN/AmNGfkLGjv0HJfa95/"
        b"SucdJSJIp8X4Yv7927e3b83vPdy7dmrZFNF9IkgGmSWyRHzuMMcPxIlHH8HbAGfAh8pKN+KRy7B/ocrE8NLr8F/d5u"
        b"vR5Yn0lAP+UlziZRSCKa9WorYIwXjKeRLtq9ZE6P+e4AZYzLyh/6xXgdr3F5CPoMKcP62UlMmmTftnyPtgeez3qBfl"
        b"ULbKb+99t0q+/5Tq/Dr00LP9P7uAN+hpAXP1OcF+VF5T5nlRfJRFxejFOiXalGG13nC626rOORi3mBcvGSfts7r2tB"
        b"BGPcHRjiOnIcK8xGXB04WubyaIXzojrwI8MZ11FIFuQ6UAY+WRHtqr7vWu/7PvO43HK6g4+OTVuOZfveVN62PzjBOO"
        b"YzjfEr14GvELc4T45jhdnQSIr/ZhrKPJM1TSPn1BEbkyccfM9rJKwYO50eu4yfVbBPTZ5YMF/X9XBJE/wZ2jjLLXPS"
        b"zE9XvaVrgceVEcXV4e359o+BT/Pz7aL349o1Lu4/wrbtM9dyXFH7rCJyLUaO04vz1SteQUFBQUHhZgHPk3Jfdtq/So"
        b"f9q4bVZXRv8Bk3kbhPxP1ms771ZLfapthfy0DnAPtf4fw3zPUsx8b5d2fMf75R3HhKX/VtRkvF0mb8+Rf2cSMYWHT+"
        b"bT7grPpgyYR8/qXAJ1JD5IVzELJ8DsY4LZOr4cL5Ny+uJ8exwmzE1YHjApd/rXPmdYDE1gGFZEOuA5iXp+uiHeZn6y"
        b"/55XVAj7om3x/Ot4/6GgXxeuR4TxpuTh9sCP94/9s+GL6vEL8BA/Df5w=="
    ),
    "external-group": (
        b"eJztWc1yEkEQnlmEEAxVsVJiYvyZo5cQpCzlCAaQeIgUJJZHUYewVexuancpwy1HfAOPOfIYHnkMjhx9g7i70w3sFJ"
        b"DEaJmS+Th8dE/39C7bM9vTfKsUy8nEwwTxEY+TO2SdTOMC0H8SlnH8IzAF7gH3NdTHgrFN0K/D/Cwi5A+gP6yVSr71"
        b"hQSMk4sJjhOFZUSlVKj6jPmC+TTQwnZvuGVw1+6ijHmZ/824mK/D+0I+B/0aycH8SS8n4+TI1F2H1buOyw1fv0F9m0"
        b"n8ozrb6ziuZTTEtVGyMnNdnK2E44h1QeauC4XlhrwucH8cRsN2mIdVYN3kBjddVuPHumU64/HMFePWD94VqeeF8U4j"
        b"4TjnIP+Iyp4K08B1n98Scl4aT3i/MJ2SY6QVMI3nn2aLrNy2vrKCzRveg2xKz9Sb6rNlnLS5y3dsoUq3vjTJLu6Ru5"
        b"dM8LfvXeHPQd4HcsCj1bBdwXVt/VPH5fB0q1a7e2yZrGrpputM5H2zafnjmHtsTlx5H8D3F/r1QR6syp4K06AkKn4z"
        b"irKoDCilZEo95oj3hP3vKUqCHeSgYfCrxNkA+yjsK5qmBVPGIV6EDpPCcl3ybF33lm4EkVeRcV717i62fwb8M7XYDu"
        b"strOf+d+ybLrd1yw5rX+TDXJwjz9OH/dUrXkFBQUFB4XbhHtRxcl920r9KBP2rst7m7LB7gkUk1olYb1ZKezu1Qp3h"
        b"2XENTqrY/wr833Pb8Q6O6P9ghv+rdCb9nL3tmJxlM9mXhAafSV2G19uHOm4AA5f1h/OPBKv+8HJCPv8y4NFm2O61dR"
        b"qwfA7GPM2R60EbZ+7szIzhOY4kp7stzlkK487Jf+gHDbYFqz6wwiLM6wOPtsN2ch/4phDndG3cLeg9Xmw/7hNtha9H"
        b"zvdlw+3p/3yHf3r/bf8H92nEL6OdAeQ="
    ),
    "soft-group": (
        b"eJztWM1u2kAQ3rVD6hKoiKKmVaK0e8ylKUWoza3QACU9JAiSqsdQaRMsgV3ZRoVbjvQNeuTIY/TIY3DMMW9AbXYH8L"
        b"aGBCKlqfdDYpjx7C/fzo7nRzFXiEe3osiDpqEVlEDTGHJ0iF+H52dcYi47XPYUsK+Onj3n9gTvn6hM/8LtJ+V83vMe"
        b"CoBx9leZhH4kwoViPlvyJPBll8u+4vf7SM0Gdaw26MdOjVpleqGbhu3pwNPkDccFvgLxutweQ/uI9RdHmvs5NXTHJp"
        b"W27dCGZ9/Ans9kvNMKOWjajtmosrnh0WfC53U+Tpefi18RJuediww7uXw2EmGDeC6KXA4ifr9UjhTq5neStWiVlOm5"
        b"btAGNRwCR+O1cFCm/T0deAy3Q+XoOIeR4jKfocV5C34ij4Hnl4/8fj2u9x8vtv6HjqA4IO7LvDjwM8akvB/DCTEOwH"
        b"1wJZyrrONY+temQ22ml8x6+8I0SMnUDcee6IfGuek9h3NKAsYV4wDwEq7lXcEf5tXlRIX++1y/2pq30v8TGEXYXmDQ"
        b"2YZgjNGUeSxVdye935uYxeSjaoPeZJwN7h9x/zGvvaIooy41Pp6KB3HmmRBa1m67pKXAeKWOedVZm+0PPLvenO0H8X"
        b"HwdInJPSAcGg61dNPyW9MZv8wF6EF2f3sh1ZCQkJCQkJC4Z/yZV7JMCbO0b3x3Q74u6qqbMXme6+Q9z8UyKL2G0kMV"
        b"/IPyyGueR5aEGbXuYFWLY95+QH69Mvb366qbF3u2hAY2MvoO3ofME9ZSzKcvl1/MHQDqDWLdflLfjI7qmwW9TslJ+x"
        b"u8ZMB7BOxPMX/wqpytEKi/xlyesPbxSfvP1LJ104D2z/7S/t1ecu8N+dQ0KEklU28D6yPi++K8+gh5wSS8T0iEC2J9"
        b"hHCpbfv9PpgsPol1EuDpbevsQfzt8HF7O0wy/qJA/kqEGyJ/IY71d/x+wFPx1l0UUN+D26v2crY/zOts2z8fke9hw7"
        b"9T32sR5nm/9T2Is4DfBsf/gw=="
    ),
    "dangling-group": (
        b"eJztWUFz0kAU3gSpFMsMTkdsrTp79GKtTEc5ggVMPVQGWqdHcWYLmSG7nWwYy61H/Bc98jM88jM49ug/qCS7j5AdQm"
        b"11xmr24/DyXt7LSzbfvuw+vlnVei77JIt8ZDLoHsqjeVxJdJ9HdTj/WUpDyqGUIxPsK8G5DWnPy+vjlNCPpf2wWav5"
        b"3lcKIE9pRcgM0kgirFql4UvgC/BpbEb93hPmEM8dgA68LN8yL/B18kjoF9K+hkry+rkpJzPoiNoex60B94jj29cN3y"
        b"fMf9TCe33uMact7s0IfuFzPJR5LuS8+J4W8rp5cX5fyNItn0/j34Y6LywpJ+moX7GK6z32FVdc0sZNcmJT4hDqTQ87"
        b"NqMcvXJszm3aWeTPUchj+Dq0Dj5WfQZDPT6TvAU/lccaiyHG0ZyNI8xvKGsvFH+Y5+cFIWG8R1IfbyCNBEKtA8CTy9"
        b"WoX8XzXPtL3yNc6A3WG3QYxQ1mU4+H+j49Yf554BeOyavWAfgezXgp9fGqGqkxDwOlxZgZoIuJbBgGmjPPZGr6hv3j"
        b"giFq8kHbIb+SZ136p6dvzI83TTO4ZEbmSxmTnPDMK5Hdmz7Sb0HwKjXj1fDBcn+okz8Ky/2gPMJ67n/HPvWIazM3at"
        b"0tR2U1Ro+zR+P1J15DQ0NDQ+NuAfpKal827F9lg/5V3e4RfDg4hUUkrBNhvWnV9l42Ky0M/bU12VGD/lcQ/4m43GYU"
        b"4h8viH+7vbP9Gn/oU4KLO8U3sX0wdT97XR8MPRVC94eTCXX/i6W8VPoh79hZINV9MPD0pn3UOP52N4U+3BJS8BfF81"
        b"cj0VD5C3VstBX1A542/lBe6D/Cbt96ttwf7qu8Gb0fle9Jw93p3xzLf2r/bv8G6izgJ54Y4BA="
    ),
    "dangling-datasets": (
        b"eJztWUFvEkEUnl2kItIEY6ytVTPHXmwraZQjWEDqoRJoDUcxmcIm7Eyzu8Ry6xH/gcceOfoTPPIzevRfVHbnPZaddK"
        b"US06g7H4e3b+a9mR32mzf73n6pV2qr2SdZ4iOTIXdInszjCtB7HtWx/yNIA+QI5NjE9pWgbx3a8zA+TUm9De1HzWrV"
        b"t75SgPMUV6TMEI0kol4tN3yJfEE+Tcyo3VsmbOY5Q9SRl6Ul50W+Xj6S+gW050gRxl+dcjJDjrnlubQ1dD1m++0PDd"
        b"8mnP+4RfcHrifsjrw3I/iF63gA81zAvvielnLRvijJnUu2llyfxr8NdV8UQV6mo3aFCq31xWdadliHNtmJxZnNuDe9"
        b"7FqCu5F+l4S8pTHztg7fV3wGYzw+A96in8pjjesRFwfGd6U+uSflojjwNScljqORLGAc+AZ6D+ToftSu7HmO9WngMV"
        b"fqDdEfdgWnDWFxzw31A34i/P6bxQFzFgfOgbfop/IYz6nzNcUO9EnCCfy7z2fHtlzX4l30X6Tj/12/ldUsD8mr1IxX"
        b"GO/wda+o2G/F2KnrXI+xa5P/EwfcY44lnGjrXikqKzF6XHvUXx/xGhoaGhoafxcwn1TrsmH9KhvUr2pWn9Gj4SkDO7"
        b"9+lSdz74vV/RfNcotifS0HFTWsfwX+H5jjWoKj/+Nr/F9v726/pO8GnNHCbuFVfP6r5AOL8l/yVApdH04m1DoYBflD"
        b"ySffiLNAqnkW8lTNKxYhjr+9DamPNqWU/CXx/NVINFT+Yhwbb0btkKeNPzQv1m/wq1/92a/t8b5KG9H7UfmeNBjTLN"
        b"iQF6DLiGAYBplrnsnUNNL412twzh52bEZuADyX09Mn4fubphkMmYH5UkYbvtTmFc8euU1gnEX8BFUEEWw="
    ),
    "wrong-geometry": (
        b"eJztWM1OIkEQ7p4RHVlIMEbW7KmPe1nDko1ylAjIenAJqPEom7TuJEy3YZooN4/4Bh45+hgefQyOHvcNXGa6CphZ8W"
        b"f3oIb+OFRXdVVXz1BdXVOX1VIlnfyUJAEch8yRDJnEPeAiG+Vx/ggoBdoDem2hfD6cWwV5BtZntuYPQb5XL5cD7fsY"
        b"0E9vTlOHGMwiquViLaAYLxhPt1ZUb5tLj6t2F3mMy81/9IvxOljRfB/kKVKA9dPDmHTIvnCVzxpdX3EvkC/TQGfsf7"
        b"/Btjq+kl5T742ShJ6juE8nsl976DcYZxyMef0EiSEXyC3LClUdeBM2HaS1ZfyE9Ml7QGP3R4mO3gIh5/arbufd4jPQ"
        b"QSIqz5dYpSXPWLHNm6zOj13BPS7UcHjiSuGP4i73TD/T/i9cpw/8TSJuaTAJGv7G+WwJ8s31guZvFzV96n68SmmK6x"
        b"jMFuL3YwHo3WJUr6hU2/3ZUdzXfE22uidSsJp0hfLH/HdxLIN5PM9sit94HriAuEW7eBwbPIy/6wF9kimlZEI8UR8U"
        b"wnGWkjBj7DY9/hw/y6D/dB2RiVn+eukj/Rd0XNmjuOp9eFwf773f2cf1MD9iPTeb+LYZpaUp/DR51N5c8QYGBgYGBm"
        b"8L+D0Z78uO+1fJsH9VcVuc7XVPsYjEOhHrzWp560u92GDYX0tBPwr7X6H9AW/7rhRo//EB+4213NpXttMRnOVz+XXy"
        b"BzUplJ0="
    ),
    "missing-root": (
        b"eJztWc1u2kAQXuOQOgQqoqhplCjtHntpRBBquRUaoKSHBIWk6jFU2hBLYFe2UeGWI32DHjnyGD3yGBxzzBtQm93B2W"
        b"2MSYjUNOyHxDCzM94ff94dDz/LhVIithVDHjQNLaEkuokRQxfzOrSfMakw2WWyHwH78rhtk9mT7PpYpfpXZj85LhY9"
        b"75EA6Ce7TCVcR2KxUC7mK54EvmhMDiK8X4pJYPGRpdd1o9b4RMwmcawO+AFf34T0C3wF4vWYPY6y7DoJdywaOjV0x8"
        b"bVju2QpmdfVzwfv5/TKt5v2Y7ZrNExKOOPz+c11k+PPRe/o1SGPRe52GzzkHiaEJ+LLJPDKO+XLuBSw/yB8xap4WNy"
        b"rhukSQzH/VnXTcPm2m3k8xYH9Fs9PCp4DAb+thlvIU7kscTtCNoH+s+oPlihMmwf+BWnUp6Pi4mgfeBqhffLO46lf2"
        b"s5xKZ6xWx06qaBK6ZuOLavHxjnptc+2z4QmZzHl4y3ECfyGM6p3ibvN2D61VboVJ8kFBSla6GAThdEURR0wzyRqnuH"
        b"vd8bCs11DmtNMks/68w/6t4xLz4SiYwvqbH+VGWYoJ5JIfLirlOaC5RX6oRX3dXp/sCr643pfrA/Dl/MMbj/CAeGQy"
        b"zdtHhrJsfLQoAeZOfj5REvISEhISHxuPB3XkkzJYWmfZOzG8pooq66GZPnuYY/sFwshzKrKDNSwT8oj7xmeWRFGFH7"
        b"AWZ1f4StB+TXSxN/XlfdvNizJTWw4fF38DrkntNIMZ++nH8yDwCoN4h1e7++GRvXN0t6g+CTznd4yYD3CFifcnH/7X"
        b"G+iqHOGnd5QuMTfvwXYtm6aUD8y1vi3++mdvfw55ZBcDqVfhdYHxHfF8PqI/gVlfA+IbFYEOsjmEltm/f7aNL9SayT"
        b"AE+z6G4I4m+X9dvfoZLyFwXyV2KxEfj/1w7vBzwVT937Aup7cHpdvJ7uD+M62+bHI/J90fB46nttTD3/bX0P9lnAH1"
        b"GZ8KQ="
    ),
    "missing-area": (
        b"eJztWMFu2kAQ3bVD6hCoiKKmUSq1e+ylUYpQw63QACU9pAiSqsdSaZNYAruyjQK3HOkf9Mgxn9Ejn8Exx/wB9Xp3IN"
        b"7GIYVICWUfEuOZndnxrmfH4/lZLpSS8a04YjAMtIRS6DqGAl0S5mH8m6BY0K6gFxrIl4OxTSFPifmJzvmvQn5YLRaZ"
        b"9lAC+Mkuc2oghUVEuZivMArxAvHU18J6H6ndpJ7TAR7iMjelX4hXcNgT8gTKivmTfkwa6MgyPZfUOq5Hm0y+jpnO2P"
        b"9Rjey1XM9u1vm94eA3Xsea8NMT5+J3jNNJ5yLHTy56PeX6FOYb8rnICjqIhfXSBVJq2Gck79A6qdJj06JNann+5Ylp"
        b"W25o3EXjuCURfmsHnwssgiEft0Xcgp0cxwo3IyoPXDzhfH+F00l54FeCU5hHYbEQlQcuV8J6ec9zzO8tj7qcr9iNzo"
        b"ltkYptWp475vetY5uN3y0PaKM8cC7iFuzkOIb3VG8zrNcX/OXWxKX+l8AoxvcCA883BGOMrolHVPefMLvewCjIGAf1"
        b"Jr2Ln3WhH/OfGLPXNC2Y0hD+dDxIcs2UZHn6r0uaCTyu9FFcdVdv14e4utq4XQ/y4+DZDDc3R9i3POqYthOWZnJhWo"
        b"jgo+Rhe/WKV1BQUFBQeFz4u67klRLmZd/o3Q1tNJnX/YqJaa6R96IWy6HMKsoMddCPqiOvRB1Zke6ofQ+rmh6T9gPq"
        b"66WRfpjX/bqYyVIGyEjwH70PuafcUq6nz2dfzD0A+g1y337c34wH/c2S2aDksPMDPjLgOwL2p1zce1PN1wj0XxOi4w"
        b"r90cD+C3Vc07bA/vkN9rvbO9tvyaeWRUl6J/0usj8ify9O6o+Ql5zKT0FhMSD3R4igxouw3geb5ye5TwJxmkUKCosD"
        b"6PND3jx99aC3M7d4PP29NuGaD9vfgzwL+AOx8tXa"
    ),
    "wrong-file-type": (
        b"eJztWc1u2kAQXtshdQhURFHTKFHaPfbSKEWo5VZogJIeEgSk6jFU2iSWwK5so8ItR/oGPXLkMXrkMTjmmDegtncH2G"
        b"0NCURqUvZDYpjx7K8/z46HH8VcIR7diSIfuo5WUAJNYsjQwbwO18+YVJjsMNlTwb4aXNtm9gTrH2tU/8Ls1XI+73sP"
        b"BcA46VUqdSSxjCjmsyVfAl+AT32V9/tIrAZx7TbowMvMnOMCX2HALrPHUJr1H/c4qaNT03AdXGk7Lmn49k3F9xmPf1"
        b"rBh03HtRo1Ojcl+IzXscHG6bLn4leEylnPRYY+uejVnOuTeNwQn4s0k4MI75fM4ULd+o6zNqnhMjk3TNIgpuv9vDAs"
        b"0+GuO2jMWxwybuX4JOczGOJxi/EW2ok8lvg7wuJA7wnV+2tUzooDP2NUQj8Sy4WwOHC9xvtlXdc2vjZd4lC9ZNXbF5"
        b"aJS5Zhus5YPzLPLf/67eKAOooDV4y30E7kMZxT3W3er8/0652ZS/0voaAI3QsFdLohiqKgCfNIat4d9n9vKSiIGMe1"
        b"BrnNOJvMP+LdMb+9qqpBlzobT1MGceqZEFpe3nVJC4HyShvxqrM+3R94dbM13Q/i4+DZApN7RDgyXWIbls1bUxle5k"
        b"L0MDvfXh7xEhISEhISDwt/5pU0U1Jo2jc6u6GMJuqalzH5nhv4PcvFMii1jlJDDfzD8sgblkeWhBm17mFV82PWfkB+"
        b"vTLy53XNy4t9W0IHGw6+w/ch85S2FPPpq8UXcw+AeoNYtx/XN6NBfbNg1Amutr/BSwa8R8D+nFSL+fJEvzFWcYX6aN"
        b"D+M7EdwzKh/fOJ9sX84etytoLf7R/sv8GfmibByYPk29D6iPi+OKs+gl9QKf8/WE6I9RHMpL7L+32waHwS6yTA0zS6"
        b"G8L422Hj9vaopPxFofyVWG6I/IU41t/j/YCn4qk7L6C+B6fX5cvp/jCvs11+PiLflw0Pp77XwtTz39b3IM4CfgPwLu"
        b"lq"
    ),
    "orphan-points": (
        b"eJztWUFv2jAUtpPSpRQkqmpd1aqbj7us6hDauA1WYHSHDkE77VgmuW0kSKYkaHDrkf2DHTnyM3bkZ/TYY/8BS2I/WD"
        b"xCCnTTOvwh8Xj25zw7+fLiPL6VC6VkfCeOPGgaWkEp9CuGHF0S9KH/jFvMbZfbvgLtq37fNm9P8eMTlfmfePtJtVj0"
        b"2EMBECe7yqyGJJYR5WK+4lnQC+hpoAR576jZpI7VAR90mZszLugVAvZ4ewJl+fGTriY1dGrojk1qHduhTa99E3uccf"
        b"zTGjls2Y7ZrLO5Yf8zXscGj9Pj98WPGLNR90WO3bno+Zzrk3jYEO+LLLfXsSAvXSClhvmV5C1aJ1V6rhu0SQ3H/Xmh"
        b"m4Yd6LfRWLckJG7t+EPBUzDk4zbXLYwTdSwxGWF5oP+I+YM1ZqPywPcEs3AcieVCWB64WQvy8o5j6Z9bDrWZXzEbnQ"
        b"vTIBVTNxx77B8Z56bXf7c8oIzywBXXLYwTdQzPqd52kDfg/s1O5FL/S2AUY+cCg89OCMZ4Il91r7DXs4WRnzGO6016"
        b"lzibnB9zr5g3XlEUP4DG46lYzCyAy5nWsyiYrtSRrrrr0/mgq9ut6TzIj9ePF5jcA8KR4VBLN61gayYXtIUQP6w9OF"
        b"4+4iUkJCQkJP4t/L6vZDslzLZ9o2c3lNFEX3V3TB5zg7zhe7EcyqyjzFAFftg+8jbJGBVhRu17WNX8iDofgBVhHPiq"
        b"u3v2mCkN2oj/Pft++mrBldwPoN4g1u3H9c24X98s6Q1KTjpf4CUD3iPgrJWLhy+q+RqB+muCV1yhPuqP/0gtWzcNGP"
        b"9kwvjX+wf7L8n7lkFJ+iD9KrQ+Ir4vRtVHyFNm5f8HywmxPkK41XaDvLcmy09inQR0mkWzIUy/XR63v8cs0y8K1a/E"
        b"ckPUL+SxwV6QBzoVn7rzAup78K/w5bPpfJjX2W5wPqLelw1R9T084jH8ufpemzBmShj5d+t7kGcBPwEakPvI"
    ),
}

# Two 2D areas: Box (stored seeds) and Box2 (spacing only), US Customary.
GEOMETRY = (
    "Geom Title=synthetic\r\nProgram Version=6.30\r\nStorage Area=Box,50,30\r\n"
    "Storage Area Surface Line= 5 \r\n              0.              0.\r\n"
    "              0.             60.\r\n            100.             60.\r\n"
    "            100.              0.\r\n              0.              0.\r\n"
    "Storage Area Type= 0 \r\nStorage Area Is2D=-1\r\n"
    "Storage Area Point Generation Data=,,10,10\r\nStorage Area 2D Points= 4 \r\n"
    "             25.             15.             75.             15.\r\n"
    "             25.             45.             75.             45.\r\n"
    "Storage Area 2D PointsPerimeterTime=26Dec2019 14:42:44\r\n"
    "Storage Area Mannings=0.05\r\n2D Cell Volume Filter Tolerance=0.01\r\n"
    "2D Composite LC=0\r\n\r\nStorage Area=Box2,150,30\r\n"
    "Storage Area Surface Line= 4 \r\n            200.              0.\r\n"
    "            200.             40.\r\n            240.             40.\r\n"
    "            240.              0.\r\nStorage Area Is2D=-1\r\n"
    "Storage Area Point Generation Data=,,8,8\r\nStorage Area 2D Points= 0 \r\n"
    "Storage Area Mannings=0.07\r\n\r\n"
)


def engine() -> Path:
    """The executable the installed wheel put in this interpreter's scripts dir."""
    exe = Path(sysconfig.get_path("scripts")) / EXE
    assert exe.is_file(), f"{exe} not installed"
    return exe


def run(exe: Path, *args: str, expect: int = 0, timeout: int = 600, env=None) -> subprocess.CompletedProcess:
    trace_env = {**(os.environ if env is None else env), "FAST_MESH_EQUIVALENCE_TRACE": "1"}
    p = subprocess.run([str(exe), *args], capture_output=True, text=True, timeout=timeout, env=trace_env)
    assert p.returncode == expect, (
        f"{args}: exit {p.returncode}, expected {expect}\nstdout:\n{p.stdout}\nstderr:\n{p.stderr}"
    )
    return p


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_outputs(manifest: dict) -> None:
    assert manifest["schema"] == "fast-mesh-run-manifest/v1", manifest["schema"]
    for key in ("geometry_text", "geometry_hdf"):
        out = manifest["outputs"][key]
        assert sha256(Path(out["path"])) == out["sha256"], key


def profile_tuple(manifest: dict) -> tuple[str, str, bool]:
    equivalent = manifest["official_equivalent"]
    assert type(equivalent) is bool, manifest
    return manifest["profile"], manifest["label"], equivalent


def assert_hec_tuple(run_result: subprocess.CompletedProcess, manifest: dict, *, repaired: bool = False) -> None:
    counters = (
        ("x86_unresolved", "hec-math-pow-x86-unresolved",
         "x86 .NET Framework Math.Pow helper was unavailable or failed to answer "
         "(fallback arithmetic can still produce matching output)"),
        ("x64_unresolved", "hec-math-pow-x64-unresolved",
         "x64 .NET Framework Math.Pow runtime was unavailable or failed to answer "
         "(fallback arithmetic can still produce matching output)"),
        ("x86_unverified_helper", "hec-math-pow-x86-unverified-helper",
         "x86 .NET Framework Math.Pow helper supplied answers without verified identity and host compatibility"),
        ("x64_unverified_runtime", "hec-math-pow-x64-unverified-runtime",
         "x64 .NET Framework Math.Pow runtime supplied answers without verified host compatibility"),
    )
    evidence = [line for line in run_result.stderr.splitlines()
                if line.startswith("[prof] hec-equivalence arithmetic ")]
    assert len(evidence) == len(manifest["areas"]), run_result.stderr
    reasons = {}
    for line in evidence:
        for counter, reason, explanation in counters:
            count = re.search(rf"\b{counter}=(\d+)\b", line)
            assert count, line
            if int(count[1]):
                reasons[reason] = explanation
    label = REPAIR_LABEL if repaired else HEC_EXACT[1]
    if reasons:
        label = "Not official-equivalent: " + ", ".join(reasons.values())
    assert profile_tuple(manifest) == (HEC_EXACT[0], label, not reasons), manifest
    assert manifest.get("equivalence_reasons", []) == list(reasons), manifest
    if repaired:
        assert manifest["input_modified_by"] == "ras-commander-repair", manifest
    if not manifest.get("dry_run"):
        assert run_result.stdout.splitlines()[0] == label, run_result.stdout


def check_usage_error(
    exe: Path, output: Path, *args: str, expected: str | tuple[str, ...]
) -> None:
    p = run(exe, "--json-errors", *args, expect=2)
    err = json.loads(p.stderr.strip().splitlines()[-1])
    assert err["schema"] == "fast-mesh-error/v1", err
    assert err["exit_code"] == 2 and err["code"] == "usage", err
    for detail in (expected,) if isinstance(expected, str) else expected:
        assert detail in err["message"], err
    assert not output.exists(), f"rejected request created {output}"


def check_profile_options(
    exe: Path, geometry: Path, root: Path, profiles: dict[str, dict], conceptual_path: Path
) -> None:
    assert set(profiles) == {
        HEC_EXACT[0], HEC702_EXACT[0], RAS2025_EXACT[0], "hec701-fast", "ras2025-fast", "rascmdr-7x"
    }
    for name, label, equivalent in (HEC_EXACT, HEC702_EXACT, RAS2025_EXACT):
        profile = profiles[name]
        assert profile["available"] is True and profile["default_for_mode"] is True, profile
        assert profile["label"] == label and profile["official_equivalent"] is equivalent, profile
    dry702 = json.loads(run(exe, "mesh", str(geometry), "--dry-run",
                            "--profile", HEC702_EXACT[0]).stdout)
    assert profile_tuple(dry702) == HEC702_EXACT, dry702
    assert profiles["ras2025-fast"]["available"] is False, profiles
    rascmdr = profiles["rascmdr-7x"]
    assert rascmdr["available"] is True and rascmdr["default_for_mode"] is False, rascmdr
    assert rascmdr["mode"] == "face_centric", rascmdr
    assert rascmdr["label"] == RASCMDR_7X_LABEL and rascmdr["official_equivalent"] is False, rascmdr
    # rascmdr-7x reads mesh tags from a 7.x geometry, so face-centric refuses it.
    dump = root / "standalone-rascmdr-7x.json"
    check_usage_error(exe, dump, "face-centric", str(conceptual_path), "--profile", "rascmdr-7x",
                      "--dump", str(dump), expected="use mesh <geometry.g##> --profile rascmdr-7x")
    for name, profile in profiles.items():
        if profile["available"]:
            continue
        out = root / f"mesh-{name}"
        check_usage_error(exe, out, "mesh", str(geometry), "--profile", name,
                          "--out-dir", str(out), expected="not implemented")
        dump = root / f"standalone-{name}.json"
        check_usage_error(exe, dump, "face-centric", str(conceptual_path), "--profile", name,
                          "--dump", str(dump), expected="not implemented")

    controls = {
        ("--seed-rules", "v6fit"): "non-hec-seed-rules",
        ("--no-enforce-breaklines",): "breakline-enforcement-disabled",
        ("--force",): "validation-override",
    }
    for flags, reason in controls.items():
        out = root / f"exact-{flags[0][2:]}"
        check_usage_error(exe, out, "mesh", str(geometry), "--profile", HEC_EXACT[0],
                          "--out-dir", str(out), *flags, expected=flags[0])
        legacy = json.loads(run(exe, "mesh", str(geometry), "--dry-run", *flags).stdout)
        profile, label, equivalent = profile_tuple(legacy)
        assert profile == HEC_EXACT[0] and not equivalent, legacy
        assert label != HEC_EXACT[1], legacy
        assert reason in legacy["equivalence_reasons"], legacy

    for mode, profile, conceptual in (
        ("legacy_701", HEC_EXACT[0], ()),
        ("face_centric", RAS2025_EXACT[0], ("--area", "Box", "--conceptual", f"Box={conceptual_path}")),
    ):
        out = root / f"{profile}-wrong-units"
        check_usage_error(exe, out, "mesh", str(geometry), "--profile", profile,
                          "--out-dir", str(out), "--si", *conceptual, expected="owning project's units")
        alternate = json.loads(run(exe, "mesh", str(geometry), "--mode", mode,
                                   "--dry-run", "--si", *conceptual).stdout)
        assert profile_tuple(alternate)[2] is False, alternate
        assert "project-unit-conflict" in alternate["equivalence_reasons"], alternate

    for flags in REPAIR_OPTIONS:
        for explicit in ((), ("--profile", HEC_EXACT[0])):
            repair_run = run(exe, "mesh", str(geometry), "--dry-run", *flags, *explicit)
            repair = json.loads(repair_run.stdout)
            assert_hec_tuple(repair_run, repair, repaired=True)
            for area in repair["areas"]:
                assert area["repair"]["applicable"] is True, area
                assert isinstance(area["repair"]["decisions"], list), area

    for explicit in ((), ("--profile", RAS2025_EXACT[0])):
        dry = json.loads(run(exe, "mesh", str(geometry), "--dry-run", "--mode", "face_centric",
                             "--area", "Box", "--conceptual", f"Box={conceptual_path}", *explicit).stdout)
        assert profile_tuple(dry) == RAS2025_EXACT, dry

        dump = root / ("standalone-explicit.json" if explicit else "standalone-default.json")
        result = run(exe, "face-centric", str(conceptual_path), "--dump", str(dump), *explicit)
        assert result.stdout.splitlines()[0] == RAS2025_EXACT[1], result.stdout
        mesh = json.loads(dump.read_text(encoding="utf-8"))
        assert profile_tuple(mesh) == RAS2025_EXACT, mesh
        assert mesh["schema"] == "face-centric-mesh/v0", mesh

    out = root / "face-centric-legacy-profile.json"
    check_usage_error(exe, out, "face-centric", str(conceptual_path), "--profile", HEC_EXACT[0],
                      "--dump", str(out), expected=HEC_EXACT[0])

    conceptual = ("--mode", "face_centric", "--area", "Box", "--conceptual", f"Box={conceptual_path}")
    controls = {
        ("--force",): "validation-override",
        ("--no-enforce-breaklines",): "legacy-controls-in-face-centric",
        **dict.fromkeys(REPAIR_OPTIONS, "legacy-controls-in-face-centric"),
    }
    for flags, reason in controls.items():
        out = root / f"ras2025-{flags[0][2:]}"
        expected = "repair" if flags in REPAIR_OPTIONS else flags[0]
        check_usage_error(exe, out, "mesh", str(geometry), "--profile", RAS2025_EXACT[0],
                          "--out-dir", str(out), *conceptual, *flags, expected=expected)
        legacy = json.loads(run(exe, "mesh", str(geometry), "--dry-run", *conceptual, *flags).stdout)
        profile, label, equivalent = profile_tuple(legacy)
        assert profile == RAS2025_EXACT[0] and not equivalent, legacy
        assert label != RAS2025_EXACT[1] and reason in legacy["equivalence_reasons"], legacy

    for explicit in ((), ("--profile", RAS2025_EXACT[0])):
        derived = json.loads(run(exe, "mesh", str(geometry), "--dry-run", "--mode", "face_centric",
                                 "--area", "Box", *explicit).stdout)
        profile, label, equivalent = profile_tuple(derived)
        assert profile == RAS2025_EXACT[0] and not equivalent, derived
        assert label != RAS2025_EXACT[1], derived
        assert "derived-7x-conceptual-input" in derived["equivalence_reasons"], derived



def check_ras2025_fallbacks(exe: Path, geometry: Path, root: Path, conceptual: Path) -> None:
    custom = json.loads(conceptual.read_text(encoding="utf-8"))
    custom["options"].update(recipe="Orthogonalize(3)", center_rule="orthogonal")
    custom_path = root / "custom.json"
    custom_path.write_text(json.dumps(custom), encoding="utf-8")
    examples = CONCEPTUAL.parents[1]
    for source, reason in (
        (custom_path, "ras2025-custom-recipe"),
        (examples / "square_hole.json", "ras2025-legacy-arc-rules"),
        (examples / "graded_breakline.json", "ras2025-legacy-arc-rules"),
    ):
        assert source.is_file(), source
        dump = root / "unqualified-topology.json"
        run(exe, "face-centric", str(source), "--profile", RAS2025_EXACT[0], "--dump", str(dump))
        standalone = json.loads(dump.read_text(encoding="utf-8"))
        mesh = json.loads(run(exe, "mesh", str(geometry), "--profile", RAS2025_EXACT[0],
                              "--area", "Box", "--conceptual", str(source), "--dry-run").stdout)
        for payload in (standalone, mesh):
            assert payload["official_equivalent"] is False, payload
            assert reason in payload["equivalence_reasons"], payload

    missing = root / "missing-conceptual.json"
    error = run(exe, "--json-errors", "face-centric", str(missing), expect=2)
    doc = json.loads(error.stderr.strip().splitlines()[-1])
    assert doc["code"] == "io" and Path(doc["path"]) == missing, doc


def check_hec_arithmetic_fallback(exe: Path, geometry: Path) -> None:
    env = {**os.environ, "FAST_MESH_NETPOW": "off"}
    for numbering, host in (("rasexe", "x86"), ("rasmapper", "x64")):
        result = run(exe, "mesh", str(geometry), "--profile", HEC_EXACT[0],
                     "--numbering", numbering, "--dry-run", env=env)
        manifest = json.loads(result.stdout)
        # The label must follow the arithmetic the run actually used. Whether
        # this geometry needs an ambiguous Math.Pow answer depends on how many
        # TIN predicates the exact in-circle filter decides without Math.Pow,
        # so only the host's own unresolved reason may appear, and only when
        # the engine counted unresolved calls (checked by assert_hec_tuple).
        assert_hec_tuple(result, manifest)
        assert set(manifest.get("equivalence_reasons", [])) <= {f"hec-math-pow-{host}-unresolved"}, manifest
        calls = [int(m[1]) for m in re.finditer(rf"\b{host}_calls=(\d+)\b", result.stderr)]
        assert calls and sum(calls) > 0, result.stderr


def check_pinned_x86_helper(exe: Path, geometry: Path, root: Path) -> None:
    if os.name != "nt":
        return
    # Prefer the helper installed next to the engine (for example, PyPI wheel smoke on a
    # fresh checkout); fall back to the local build output from tools/netpow/build_netpow32.py.
    installed = exe.parent / "netpow32.exe"
    built = Path(__file__).resolve().parents[1] / "target/netpow/netpow32.exe"
    helper = installed if installed.is_file() else built
    assert helper.is_file(), (
        f"neither {installed} nor {built} found: install the Windows wheel or run tools/netpow/build_netpow32.py"
    )
    expected = (Path(__file__).resolve().parents[1] / "tools/netpow/netpow32.sha256").read_text(encoding="utf-8").strip()
    actual = sha256(helper)
    assert actual == expected, f"{helper.name} SHA-256 mismatch. Expected {expected}, got {actual}"
    scripts = root / "pinned-helper"
    scripts.mkdir()
    engine_copy = scripts / EXE
    shutil.copy2(exe, engine_copy)
    adjacent = scripts / "netpow32.exe"
    shutil.copy2(helper, adjacent)
    env = {k: v for k, v in os.environ.items()
           if k.upper() not in {"FAST_MESH_NETPOW", "FAST_MESH_NETPOW32"}}
    args = ("mesh", str(geometry), "--area", "Box", "--profile", HEC_EXACT[0], "--dry-run")
    for executable, environment in (
        (engine_copy, env),
        (exe, {**env, "FAST_MESH_NETPOW32": str(helper)}),
    ):
        result = run(executable, *args, env=environment)
        manifest = json.loads(result.stdout)
        assert profile_tuple(manifest) == HEC_EXACT, manifest
        assert_hec_tuple(result, manifest)

    # A PE overlay leaves the program's numerical probes intact and changes its digest.
    with adjacent.open("ab") as handle:
        handle.write(b"untrusted helper overlay")
    # The helper is asked only about ambiguous squares and roots, which the
    # exact in-circle filter may leave none of on this geometry. Its answers
    # can mark the run only when it was asked (assert_hec_tuple checks the
    # label against the engine's counts), and only with this reason.
    result = run(engine_copy, *args, env=env)
    manifest = json.loads(result.stdout)
    assert_hec_tuple(result, manifest)
    assert set(manifest.get("equivalence_reasons", [])) <= {"hec-math-pow-x86-unverified-helper"}, manifest


# A rotated pentagon (7.3 ft spacing, about 8,900 x86 Math.Pow calls) whose generated seeds need
# the .NET Framework helper for some calls: without the helper the run reports unresolved calls.
BAND_GEOMETRY = (
    "Geom Title=band\r\nProgram Version=6.30\r\nStorage Area=A,409537.18,1802597.31\r\n"
    "Storage Area Surface Line= 5 \r\n"
    "   409537.180000  1802597.310000\r\n   409269.817792  1802733.388836\r\n"
    "   409405.896628  1803000.751044\r\n   409606.658058  1802932.232080\r\n"
    "   409673.258836  1802864.672208\r\n"
    "Storage Area Type= 0 \r\nStorage Area Is2D=-1\r\n"
    "Storage Area Point Generation Data=,,7.3,7.3\r\nStorage Area 2D Points= 0 \r\n"
    "Storage Area Mannings=0.05\r\n\r\n"
)


def x86_counts(result: subprocess.CompletedProcess) -> dict[str, int]:
    counts = {"x86_calls": 0, "x86_unresolved": 0, "x86_unverified_helper": 0}
    for line in result.stderr.splitlines():
        if line.startswith("[prof] hec-equivalence arithmetic "):
            for key in counts:
                counts[key] += int(re.search(rf"\b{key}=(\d+)\b", line)[1])
    return counts


def check_installed_x86_helper(exe: Path, root: Path) -> None:
    """The Windows wheel installs the pinned helper next to the engine, and the engine uses it."""
    installed = exe.parent / "netpow32.exe"
    if os.name != "nt":
        assert not installed.exists(), f"{installed} is a Windows helper; non-Windows wheels must not ship it"
        return
    pinned = (Path(__file__).resolve().parents[1] / "tools/netpow/netpow32.sha256").read_text(encoding="utf-8").strip()
    assert installed.is_file(), f"the Windows wheel did not install {installed.name} next to {exe.name}"
    assert sha256(installed) == pinned, f"installed {installed.name} is not the pinned helper"
    project = root / "band"
    project.mkdir()
    (project / "Band.prj").write_text("Proj Title=Band\r\nGeom File=g01\r\nEnglish Units\r\n")
    geometry = project / "Band.g01"
    geometry.write_bytes(BAND_GEOMETRY.encode())
    env = {k: v for k, v in os.environ.items() if k.upper() not in {"FAST_MESH_NETPOW", "FAST_MESH_NETPOW32"}}
    args = ("mesh", str(geometry), "--profile", HEC_EXACT[0], "--numbering", "rasexe", "--dry-run")
    # The engine alone (copied away from the helper) leaves calls unresolved ...
    alone = root / "engine-alone"
    alone.mkdir()
    shutil.copy2(exe, alone / EXE)
    result = run(alone / EXE, *args, env=env)
    without = x86_counts(result)
    assert without["x86_calls"] > 0 and without["x86_unresolved"] > 0, without
    assert_hec_tuple(result, json.loads(result.stdout))
    # ... and the installed engine resolves them with the bundled, verified helper.
    result = run(exe, *args, env=env)
    manifest = json.loads(result.stdout)
    counts = x86_counts(result)
    assert counts["x86_calls"] == without["x86_calls"], (counts, without)
    assert counts["x86_unresolved"] == 0 and counts["x86_unverified_helper"] == 0, counts
    assert_hec_tuple(result, manifest)
    assert profile_tuple(manifest) == HEC_EXACT, manifest
    print(f"  bundled {installed.name}: {without['x86_unresolved']} of {counts['x86_calls']} "
          "x86 Math.Pow calls resolved by the helper")


def check_hec_numbering_fallback(exe: Path, root: Path) -> None:
    geometry = root / "NumberingFallback.g01"
    text = GEOMETRY.replace("Storage Area 2D Points= 4", "Storage Area 2D Points= 5", 1)
    near_duplicate = f"{25.005:16.9f}{15.0001:16.9f}\r\n"
    text = text.replace("Storage Area 2D PointsPerimeterTime", near_duplicate + "Storage Area 2D PointsPerimeterTime", 1)
    geometry.write_bytes(text.encode())
    manifest = json.loads(run(exe, "mesh", str(geometry), "--area", "Box",
                              "--profile", HEC_EXACT[0], "--seeds", "stored", "--us", "--dry-run").stdout)
    assert manifest["validation_passed"], manifest
    assert manifest["official_equivalent"] is False, manifest
    assert "hec-numbering-fallback" in manifest["equivalence_reasons"], manifest


def check_standalone_feature_units(exe: Path, geometry: Path, root: Path) -> None:
    # The SI geometry has no owning project and its HDF participates in the US
    # dry run as a feature source even though the output mode is standalone.
    metric = root / "Metric.g01"
    metric.write_bytes(geometry.read_bytes())
    output = root / "MetricOut.g01"
    run(exe, "mesh", str(metric), "--si", "--out-geom", str(output))
    source = str(output) + ".hdf"
    flags = ("--hdf", "standalone", "--source-hdf", source)
    out = root / "refused-feature-units"
    check_usage_error(exe, out, "mesh", str(geometry), "--profile", HEC_EXACT[0],
                      "--out-dir", str(out), *flags, expected="source HDF feature units")
    manifest = json.loads(run(exe, "mesh", str(geometry), "--dry-run", *flags).stdout)
    assert manifest["official_equivalent"] is False, manifest
    assert "feature-source-unit-conflict" in manifest["equivalence_reasons"], manifest


def check_partial_source_features(exe: Path, geometry: Path, root: Path) -> None:
    group = "Geometry/2D Flow Area Refinement Regions"
    complete = root / "complete-regions.hdf"
    incomplete = root / "incomplete-regions.hdf"
    complete.write_bytes(zlib.decompress(base64.b64decode(REGION_HDF_COMPLETE)))
    incomplete.write_bytes(zlib.decompress(base64.b64decode(REGION_HDF_PARTIAL)))

    flags = ("--hdf", "standalone", "--area", "Box", "--us")
    complete_run = run(exe, "mesh", str(geometry), "--profile", HEC_EXACT[0],
                       "--source-hdf", str(complete), "--dry-run", *flags)
    good = json.loads(complete_run.stdout)
    assert_hec_tuple(complete_run, good)
    assert good["areas"][0]["enforced_lines"]["refinement_regions"] == ["Interior"], good
    assert not good.get("skipped_source_features"), good

    flags = (*flags, "--source-hdf", str(incomplete))
    out = root / "refused-partial-source"
    for output in (("--dry-run",), ("--out-dir", str(out))):
        check_usage_error(exe, out, "mesh", str(geometry), "--profile", HEC_EXACT[0],
                          *output, *flags, expected=(group, "Polygon Info"))

    partial_run = run(exe, "mesh", str(geometry), "--dry-run", *flags)
    partial = json.loads(partial_run.stdout)
    assert partial["validation_passed"], partial
    assert profile_tuple(partial)[2] is False, partial
    assert "source-hdf-features-skipped" in partial["equivalence_reasons"], partial
    assert partial["areas"][0]["enforced_lines"]["refinement_regions"] == [], partial
    (skip,) = partial["skipped_source_features"]
    assert skip["group"] == group and skip["dataset"] == "Polygon Info", skip
    assert skip["row"] == 0 and skip["name"] == "Interior", skip
    assert isinstance(skip["reason"], str) and skip["reason"], skip


def check_source_feature_links(exe: Path, geometry: Path, root: Path) -> None:
    group = "Geometry/2D Flow Area Refinement Regions"
    # The complete target sits beside the external link and is resolvable.
    (root / "complete-regions.hdf").write_bytes(
        zlib.decompress(base64.b64decode(REGION_HDF_COMPLETE))
    )
    for name, payload in REGION_HDF_LINK_CASES.items():
        source = root / f"{name}.hdf"
        source.write_bytes(zlib.decompress(base64.b64decode(payload)))
        flags = ("--hdf", "standalone", "--area", "Box", "--us", "--source-hdf", str(source))
        exact = ("mesh", str(geometry), "--profile", HEC_EXACT[0], *flags)
        if name == "absent":
            result = run(exe, *exact, "--dry-run")
            manifest = json.loads(result.stdout)
            assert_hec_tuple(result, manifest)
            assert manifest["areas"][0]["enforced_lines"]["refinement_regions"] == [], manifest
            assert not manifest.get("skipped_source_features"), manifest
            continue

        out = root / f"refused-{name}"
        location = {
            "missing-root": "Geometry",
            "missing-area": "2D Flow Areas/Box",
            "wrong-file-type": "File Type",
            "wrong-geometry": "Geometry",
        }.get(name, group)
        for output in (("--dry-run",), ("--out-dir", str(out))):
            check_usage_error(exe, out, *exact, *output, expected=location)

        result = run(exe, "mesh", str(geometry), "--dry-run", *flags)
        manifest = json.loads(result.stdout)
        assert manifest["validation_passed"], manifest
        assert profile_tuple(manifest)[2] is False, manifest
        assert "source-hdf-features-skipped" in manifest["equivalence_reasons"], manifest
        assert manifest["areas"][0]["enforced_lines"]["refinement_regions"] == [], manifest
        skips = manifest["skipped_source_features"]
        assert any(location in skip["group"] or location in skip["reason"] for skip in skips), manifest
        if name == "orphan-points":
            assert any(skip["dataset"] == "Polygon Points" and "orphaned" in skip["reason"]
                       for skip in skips), manifest
        if name == "dangling-datasets":
            assert any(skip["dataset"] == "Attributes" for skip in skips), manifest


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--geometry", type=Path, help="also mesh this real .g## (project copy)")
    args = ap.parse_args()

    exe = engine()
    version = importlib.metadata.version(DIST)
    print(f"engine {exe} (wheel {version})")

    line = run(exe, "--version").stdout.strip()
    engine_version = line.removeprefix(f"{DIST} ").split(" (", 1)[0]
    # The engine reports Cargo SemVer, while the wheel uses PEP 440.
    wheel_suffix = {"alpha": "a", "beta": "b", "rc": "rc"}
    expected_wheel_version = re.sub(
        r"-(alpha|beta|rc)\.(\d+)$",
        lambda match: wheel_suffix[match[1]] + match[2],
        engine_version,
    )
    assert line.startswith(f"{DIST} {engine_version} ("), line
    assert expected_wheel_version == version, line
    assert line.endswith(", hdf5)"), f"wheel engine must be built with hdf5: {line}"
    print(" ", line)

    caps = json.loads(run(exe, "capabilities", "--json").stdout)
    assert caps["schema"] == "fast-mesh-capabilities/v1", caps
    assert caps["tool"]["version"] == engine_version, caps["tool"]
    expected_commit = os.environ.get("FAST_MESH_GIT_SHA")
    if expected_commit:
        assert caps["tool"]["git_commit"] == expected_commit, caps["tool"]
    assert caps["tool"]["hdf5_feature"] is True, caps["tool"]
    assert caps["tool"]["hdf5_library"], caps["tool"]
    assert "fast-mesh-run-manifest/v1" in caps["manifest_schemas"], caps
    assert {"auto", "replace", "standalone"} <= set(caps["commands"]["mesh"]["hdf_modes"])
    print(f"  capabilities: HDF5 {caps['tool']['hdf5_library']}, commit {caps['tool']['git_commit']}")

    with tempfile.TemporaryDirectory(prefix="fast-mesh-smoke-") as tmp:
        root = Path(tmp)
        # A typed error: JSON on the last stderr line, exit 2, nothing written.
        p = run(exe, "--json-errors", "mesh", str(root / "missing.g01"), "--dry-run", expect=2)
        err = json.loads(p.stderr.strip().splitlines()[-1])
        assert err["schema"] == "fast-mesh-error/v1" and err["exit_code"] == 2, err
        assert err["code"] in caps["errors"]["codes"], err
        print(f"  --json-errors: code {err['code']!r}")
        p = run(exe, "--json-errors", "mesh", "x.g01", "--bogus", expect=2)
        assert json.loads(p.stderr.strip().splitlines()[-1])["code"] == "usage", p.stderr

        project = root / "proj"
        project.mkdir()
        (project / "Syn.prj").write_text("Proj Title=Syn\r\nGeom File=g01\r\nEnglish Units\r\n")
        geometry = project / "Syn.g01"
        geometry.write_bytes(GEOMETRY.encode())
        before = sha256(geometry)

        dry_run = run(exe, "mesh", str(geometry), "--dry-run")
        dry = json.loads(dry_run.stdout)
        assert dry["schema"] == "fast-mesh-run-manifest/v1" and dry["validation_passed"], dry
        assert [a["name"] for a in dry["areas"]] == ["Box", "Box2"], dry["areas"]

        assert_hec_tuple(dry_run, dry)
        assert dry["equivalence_input_scope"] == "geometry-text-only", dry
        profiles = {p["name"]: p for p in caps["commands"]["mesh"]["profiles"]}
        conceptual_doc = json.loads(CONCEPTUAL.read_text(encoding="utf-8"))
        conceptual_doc["options"]["arc_rules"] = "ras2025"
        conceptual_path = root / "ras2025-conceptual.json"
        conceptual_path.write_text(json.dumps(conceptual_doc), encoding="utf-8")
        check_profile_options(exe, geometry, root, profiles, conceptual_path)
        check_ras2025_fallbacks(exe, geometry, root, conceptual_path)
        check_standalone_feature_units(exe, geometry, root)
        check_partial_source_features(exe, geometry, root)
        check_source_feature_links(exe, geometry, root)
        check_hec_numbering_fallback(exe, root)
        check_hec_arithmetic_fallback(exe, geometry)
        check_pinned_x86_helper(exe, geometry, root)
        check_installed_x86_helper(exe, root)
        print("  profile selection, equivalence qualifications, and standalone output passed")
        out = root / "meshed"
        written = run(exe, "mesh", str(geometry), "--out-dir", str(out),
                      "--profile", "hec701-exact", "--numbering", "rasmapper")
        manifest = json.loads((out / "Syn.g01.fast-mesh.json").read_text())
        check_outputs(manifest)
        assert_hec_tuple(written, manifest)
        assert manifest["validation_passed"], manifest
        assert manifest["tool"]["version"] == engine_version, manifest["tool"]
        assert sha256(geometry) == before, "input modified"
        cells = {a["name"]: a["mesh"]["real_cells"] for a in manifest["areas"]}
        print(f"  synthetic mesh --out-dir: {cells} ({manifest['hdf']['mode']})")

        repaired_out = root / "repaired"
        repaired = run(exe, "mesh", str(geometry), "--profile", HEC_EXACT[0],
                       "--repair", "--numbering", "rasmapper", "--out-dir", str(repaired_out))
        manifest = json.loads((repaired_out / "Syn.g01.fast-mesh.json").read_text())
        check_outputs(manifest)
        assert_hec_tuple(repaired, manifest, repaired=True)

        single_geometry = project / "Single.g01"
        single_geometry.write_bytes(GEOMETRY.split("Storage Area=Box2", 1)[0].encode())
        ras2025_geometry = root / "ras2025.g01"
        ras2025 = run(exe, "mesh", str(single_geometry), "--profile", RAS2025_EXACT[0],
                      "--conceptual", str(conceptual_path), "--us", "--out-geom", str(ras2025_geometry))
        assert ras2025.stdout.splitlines()[0] == RAS2025_EXACT[1], ras2025.stdout
        manifest = json.loads((root / "ras2025.g01.fast-mesh.json").read_text())
        check_outputs(manifest)
        assert profile_tuple(manifest) == RAS2025_EXACT, manifest

        if args.geometry:
            src = args.geometry.resolve()
            # Copy the project to a local folder first: the engine also refuses a
            # destination inside the source project.
            local = root / "real-src"
            shutil.copytree(src.parent, local)
            g = local / src.name
            before = sha256(g)
            out = root / "real-meshed"
            p = run(exe, "--json-errors", "mesh", str(g), "--out-dir", str(out))
            manifest = json.loads((out / (src.name + ".fast-mesh.json")).read_text())
            check_outputs(manifest)
            assert sha256(g) == before, "input modified"
            for a in manifest["areas"]:
                print(
                    f"  {src.name} {a['name']} [{a['mode']}]: {a['mesh']['real_cells']} cells, "
                    f"{a['mesh']['faces']} faces, validation errors {a['validation']['errors']}"
                )
            print(f"  hdf mode {manifest['hdf']['mode']}, validation_passed {manifest['validation_passed']}")
    print("smoke test passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
