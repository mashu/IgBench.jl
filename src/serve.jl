# serve.jl — static HTTP for a run directory (CORS open for the Pages viewer).

const VIEWER_PAGES_URL = "https://mashu.github.io/IgBench.jl/dev/viewer/"

"""
    serve(root; host="127.0.0.1", port=8765, wait=true)

Serve a run directory so the WASM viewer can fetch `report.json` and gzipped
AIRR. CORS is `*` so the GitHub Pages viewer can load a local run.

Call `serve("runs/full/demo")`, then open
`https://mashu.github.io/IgBench.jl/dev/viewer/?run=http://127.0.0.1:8765/`.

Returns the listening `Sockets.TCPServer`. With `wait=true` (default) this
blocks until the server is closed. `port=0` picks an ephemeral port.
"""
function serve(root::AbstractString; host::AbstractString="127.0.0.1",
               port::Integer=8765, wait::Bool=true)
    root = abspath(expanduser(root))
    isdir(root) || error("not a directory: $root")
    server = listen(parse(IPAddr, host), Int(port))
    _, bound = getsockname(server)
    url_host = host == "0.0.0.0" || host == "::" ? "127.0.0.1" : host
    println("IgBench serving $root")
    println("  files:  http://$url_host:$bound/")
    println("  viewer: $(VIEWER_PAGES_URL)?run=http://$url_host:$bound/")
    task = @async accept_http_loop(server, root)
    wait && Base.wait(task)
    server
end

function accept_http_loop(server::Sockets.TCPServer, root::AbstractString)
    while isopen(server)
        sock = accept(server)
        @async handle_http_client(sock, root)
    end
end

function handle_http_client(sock::Sockets.TCPSocket, root::AbstractString)
    req = read_http_request(sock)
    req === nothing && (close(sock); return)
    method, target = req
    method == "OPTIONS" && (write_http(sock, 204, "No Content", ""; cors=true); close(sock); return)
    (method == "GET" || method == "HEAD") ||
        (write_http(sock, 405, "Method Not Allowed", "method not allowed"); close(sock); return)
    path = safe_fs_path(root, target)
    path === nothing && (write_http(sock, 403, "Forbidden", "forbidden"); close(sock); return)
    if isdir(path)
        index = joinpath(path, "report.html")
        path = isfile(index) ? index : nothing
        path === nothing && (write_http(sock, 404, "Not Found", "no report.html in this directory"); close(sock); return)
    end
    isfile(path) || (write_http(sock, 404, "Not Found", "not found"); close(sock); return)
    bytes = read(path)
    write_http(sock, 200, "OK", bytes; mime=http_mime(path), head=method == "HEAD")
    close(sock)
end

function read_http_request(sock::Sockets.TCPSocket)
    line = readline(sock; keep=false)
    isempty(line) && return nothing
    parts = split(line; limit=3)
    length(parts) < 2 && return nothing
    n = 0
    while n < 64 && isopen(sock)
        h = readline(sock; keep=false)
        (isempty(h) || h == "\r") && break
        n += 1
    end
    (uppercase(String(parts[1])), String(parts[2]))
end

function hex_nibble(b::UInt8)
    (UInt8('0') <= b <= UInt8('9')) && return Int(b - UInt8('0'))
    (UInt8('a') <= b <= UInt8('f')) && return Int(b - UInt8('a') + 10)
    (UInt8('A') <= b <= UInt8('F')) && return Int(b - UInt8('A') + 10)
    -1
end

function url_decode(s::AbstractString)
    bytes = codeunits(s)
    out = UInt8[]
    i = 1
    n = length(bytes)
    while i <= n
        b = bytes[i]
        if b == UInt8('%') && i + 2 <= n
            hi = hex_nibble(bytes[i + 1])
            lo = hex_nibble(bytes[i + 2])
            if hi >= 0 && lo >= 0
                push!(out, UInt8(hi * 16 + lo))
                i += 3
                continue
            end
        end
        push!(out, b == UInt8('+') ? UInt8(' ') : b)
        i += 1
    end
    String(out)
end

"""Map a URL path onto `root`, or `nothing` if it escapes the directory."""
function safe_fs_path(root::AbstractString, url_path::AbstractString)
    root = abspath(root)
    rel = url_path
    q = findfirst('?', rel)
    q !== nothing && (rel = rel[1:prevind(rel, q)])
    rel = url_decode(rel)
    startswith(rel, '/') && (rel = rel[2:end])
    isempty(rel) && return root
    parts = split(rel, '/'; keepempty=false)
    for p in parts
        (p == ".." || p == "." || occursin('\0', p)) && return nothing
    end
    cand = abspath(joinpath(root, parts...))
    sep = Base.Filesystem.path_separator
    prefix = endswith(root, sep) ? root : root * sep
    (cand == root || startswith(cand, prefix)) ? cand : nothing
end

function http_mime(path::AbstractString)
    ext = lowercase(splitext(path)[2])
    ext == ".json" && return "application/json; charset=utf-8"
    ext == ".html" && return "text/html; charset=utf-8"
    ext == ".wasm" && return "application/wasm"
    ext == ".gz" && return "application/gzip"
    ext == ".fasta" && return "text/plain; charset=utf-8"
    ext == ".fa" && return "text/plain; charset=utf-8"
    ext == ".md" && return "text/markdown; charset=utf-8"
    ext == ".tsv" && return "text/tab-separated-values; charset=utf-8"
    ext == ".css" && return "text/css; charset=utf-8"
    ext == ".js" && return "text/javascript; charset=utf-8"
    "application/octet-stream"
end

function write_http(sock, status::Int, reason::AbstractString, body::Vector{UInt8};
                    mime::AbstractString="text/plain; charset=utf-8",
                    cors::Bool=true, head::Bool=false)
    io = IOBuffer()
    print(io, "HTTP/1.1 ", status, " ", reason, "\r\n")
    cors && print(io, "Access-Control-Allow-Origin: *\r\n")
    cors && print(io, "Access-Control-Allow-Methods: GET, HEAD, OPTIONS\r\n")
    cors && print(io, "Access-Control-Allow-Headers: *\r\n")
    print(io, "Content-Type: ", mime, "\r\n")
    print(io, "Content-Length: ", length(body), "\r\n")
    print(io, "Connection: close\r\n\r\n")
    write(sock, take!(io))
    head || write(sock, body)
    flush(sock)
end

write_http(sock, status::Int, reason::AbstractString, body::AbstractString; kwargs...) =
    write_http(sock, status, reason, Vector{UInt8}(String(body)); kwargs...)
