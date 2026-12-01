// Command lookup generates the source lookup index.
package main

import (
	"bytes"
	"fmt"
	"go/ast"
	"go/doc"
	"go/parser"
	"go/token"
	"os"
	"path/filepath"
	"strings"
)

func main() {
	var out bytes.Buffer
	fmt.Fprintln(&out, "# Source lookup index")
	fmt.Fprintln(&out)
	fmt.Fprintln(&out, "From the repository root, generate with `go run ./_lookup` and check with `go run ./_lookup -check`.")
	fmt.Fprintln(&out)
	fmt.Fprintln(&out, "This index covers the root package and omits tests, examples, and tooling.")
	fmt.Fprintln(&out)
	fmt.Fprintln(&out, "| Symbol | File | Description |\n|---|---|---|")
	files, err := filepath.Glob("*.go")
	check(err)
	for _, path := range files {
		if strings.HasSuffix(path, "_test.go") {
			continue
		}
		f, err := parser.ParseFile(token.NewFileSet(), path, nil, parser.ParseComments)
		check(err)
		if f.Doc != nil {
			fmt.Fprintf(&out, "| `package %s` | `%s` | %s |\n", f.Name.Name, path, doc.Synopsis(f.Doc.Text()))
		}
		for _, decl := range f.Decls {
			switch d := decl.(type) {
			case *ast.FuncDecl:
				if !d.Name.IsExported() {
					continue
				}
				name := d.Name.Name
				if d.Recv != nil {
					recv := d.Recv.List[0].Type
					if star, ok := recv.(*ast.StarExpr); ok {
						recv = star.X
					}
					switch generic := recv.(type) {
					case *ast.IndexExpr:
						recv = generic.X
					case *ast.IndexListExpr:
						recv = generic.X
					}
					if id, ok := recv.(*ast.Ident); ok {
						name = id.Name + "." + name
					}
				}
				row(&out, name, path, d.Doc)
			case *ast.GenDecl:
				for _, spec := range d.Specs {
					if value, ok := spec.(*ast.ValueSpec); ok {
						comment := value.Doc
						if comment == nil {
							comment = d.Doc
						}
						for _, name := range value.Names {
							if name.IsExported() {
								row(&out, name.Name, path, comment)
							}
						}
					}
					t, ok := spec.(*ast.TypeSpec)
					if !ok || !t.Name.IsExported() {
						continue
					}
					comment := t.Doc
					if comment == nil {
						comment = d.Doc
					}
					row(&out, t.Name.Name, path, comment)
				}
			}
		}
	}
	path := "docs/lookup-index.md"
	if len(os.Args) == 2 && os.Args[1] == "-check" {
		old, err := os.ReadFile(path)
		check(err)
		if !bytes.Equal(old, out.Bytes()) {
			fmt.Fprintln(os.Stderr, "lookup index is stale; run go run ./_lookup")
			os.Exit(1)
		}
		return
	}
	if len(os.Args) != 1 {
		fmt.Fprintln(os.Stderr, "usage: go run ./_lookup [-check]")
		os.Exit(2)
	}
	check(os.WriteFile(path, out.Bytes(), 0644))
}

func row(out *bytes.Buffer, name, path string, comment *ast.CommentGroup) {
	description := ""
	if comment != nil {
		description = doc.Synopsis(comment.Text())
	}
	description = strings.ReplaceAll(description, "|", "&#124;")
	fmt.Fprintf(out, "| `%s` | `%s` | %s |\n", name, path, description)
}

func check(err error) {
	if err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}
