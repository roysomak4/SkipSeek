MODULE  := github.com/roysomak4/SkipSeek
CMD     := ./cmd/skipseek
BINARY  := skipseek
DIST    := dist

# Release builds are static (CGO_ENABLED=0 - biogo/hts is pure Go, so this
# is always safe), stripped (-s -w), and filesystem-path-free (-trimpath),
# for small, reproducible, dependency-free binaries.
#
# RELEASE=1 marks the binaries as released, dropping "-dev" from their
# version. Only "make release", as run by the release workflow, sets it.
RELEASE     ?=
LDFLAGS      = -s -w $(if $(RELEASE),-X $(MODULE)/internal/version.release=true)
BUILD_FLAGS  = -trimpath -ldflags "$(LDFLAGS)"

GOVULNCHECK := golang.org/x/vuln/cmd/govulncheck@v1.11.0

.PHONY: all build test vet fmt fmt-check tidy clean dist checksums release help \
        lint vuln check bump-patch bump-minor bump-major promote \
        build-darwin-amd64 build-darwin-arm64 \
        build-linux-amd64 build-linux-arm64 \
        build-windows-amd64 build-windows-arm64

all: build

## build: compile a native binary for the current OS/arch into ./skipseek
build:
	go build -o $(BINARY) $(CMD)

## test: run the test suite
test:
	go test ./...

## vet: run go vet
vet:
	go vet ./...

## fmt: apply gofmt formatting to the whole tree
fmt:
	gofmt -w .

## fmt-check: fail if any file isn't gofmt-formatted
fmt-check:
	@out="$$(gofmt -l .)"; \
	if [ -n "$$out" ]; then \
		echo "gofmt needed on:"; echo "$$out"; exit 1; \
	fi

## lint: run golangci-lint (same version as CI: 2.14)
lint:
	golangci-lint run ./...

## vuln: scan the code and its dependencies for known vulnerabilities
vuln:
	go run $(GOVULNCHECK) ./...

## check: everything CI checks on this platform; run before opening a PR
check: lint vuln
	go mod tidy -diff
	go test -race ./...

## bump-patch: next version for bug fixes (1.2.3 -> 1.2.4)
## bump-minor: next version for new features (1.2.3 -> 1.3.0)
## bump-major: next version for breaking changes (1.2.3 -> 2.0.0)
bump-patch bump-minor bump-major:
	@scripts/bump_version.sh $(@:bump-%=%)

## promote: release what is on test, by fast-forwarding main to it
promote:
	@scripts/promote.sh

## tidy: run go mod tidy
tidy:
	go mod tidy

## clean: remove build artifacts
clean:
	rm -rf $(DIST) $(BINARY) $(BINARY).exe

## build-darwin-amd64: cross-compile for macOS (Intel)
build-darwin-amd64:
	mkdir -p $(DIST)
	GOOS=darwin GOARCH=amd64 CGO_ENABLED=0 go build $(BUILD_FLAGS) -o $(DIST)/$(BINARY)-darwin-amd64 $(CMD)

## build-darwin-arm64: cross-compile for macOS (Apple Silicon)
build-darwin-arm64:
	mkdir -p $(DIST)
	GOOS=darwin GOARCH=arm64 CGO_ENABLED=0 go build $(BUILD_FLAGS) -o $(DIST)/$(BINARY)-darwin-arm64 $(CMD)

## build-linux-amd64: cross-compile for Linux (x86_64)
build-linux-amd64:
	mkdir -p $(DIST)
	GOOS=linux GOARCH=amd64 CGO_ENABLED=0 go build $(BUILD_FLAGS) -o $(DIST)/$(BINARY)-linux-amd64 $(CMD)

## build-linux-arm64: cross-compile for Linux (ARM64)
build-linux-arm64:
	mkdir -p $(DIST)
	GOOS=linux GOARCH=arm64 CGO_ENABLED=0 go build $(BUILD_FLAGS) -o $(DIST)/$(BINARY)-linux-arm64 $(CMD)

## build-windows-amd64: cross-compile for Windows (x86_64)
build-windows-amd64:
	mkdir -p $(DIST)
	GOOS=windows GOARCH=amd64 CGO_ENABLED=0 go build $(BUILD_FLAGS) -o $(DIST)/$(BINARY)-windows-amd64.exe $(CMD)

## build-windows-arm64: cross-compile for Windows (ARM64)
build-windows-arm64:
	mkdir -p $(DIST)
	GOOS=windows GOARCH=arm64 CGO_ENABLED=0 go build $(BUILD_FLAGS) -o $(DIST)/$(BINARY)-windows-arm64.exe $(CMD)

## dist: cross-compile release binaries for macOS/Linux/Windows x amd64/arm64 into ./dist
dist: build-darwin-amd64 build-darwin-arm64 build-linux-amd64 build-linux-arm64 build-windows-amd64 build-windows-arm64

## checksums: write dist/SHA256SUMS covering every dist/ artifact
checksums: dist
	cd $(DIST) && shasum -a 256 -- * > SHA256SUMS

## release: run tests and vet, then build+checksum every platform as a released version (used by the release workflow)
release: RELEASE = 1
release: test vet dist checksums

## help: list available targets
help:
	@grep -E '^## ' $(MAKEFILE_LIST) | sed 's/^## /  /' | sort
