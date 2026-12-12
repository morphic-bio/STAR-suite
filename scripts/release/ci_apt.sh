#!/usr/bin/env bash
# The hosted Ubuntu runners also configure unrelated package feeds. All
# build and packaging prerequisites come from the signed Ubuntu archives.
# Scope this choice to our apt-get calls and keep the runner configuration.
ci_apt_get() {
    local -a options=()
    if [[ -s /etc/apt/sources.list.d/ubuntu.sources ]]; then
        options=(-o Dir::Etc::sourcelist=/etc/apt/sources.list.d/ubuntu.sources
                 -o Dir::Etc::sourceparts=-)
    fi
    sudo apt-get "${options[@]}" "$@"
}
