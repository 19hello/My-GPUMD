# Install/uninstall package files in LAMMPS.
# mode = 0/1/2 for uninstall/install/update

mode=$1

action () {
    src=$1
    dst=../$1
    dep=$2

    if (test "$mode" = 0) then
        rm -f "$dst"
    elif (! cmp -s "$src" "$dst") then
        if (test -z "$dep" || test -e "../$dep") then
            mkdir -p "$(dirname "$dst")"
            cp "$src" "$dst"
            if (test "$mode" = 2) then
                echo "  updating src/$1"
            fi
        fi
    elif (test -n "$dep") then
        if (test ! -e "../$dep") then
            rm -f "$dst"
        fi
    fi
}

for file in *.cpp *.h *.cu; do
    action "$file"
done

action utilities/nep_utilities.cuh
