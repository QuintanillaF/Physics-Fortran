program ejercicio4_1
        use modulo_laplace
        use modulo_leer
        implicit none

        integer::n,max_iter,i,j,iter_final,nparam
        real(8)::L,TOL,h
        real(8),allocatable::V(:,:),parametros(:)
        logical::convergencia

        call leer_filas_reales("entrada4_1.dat",parametros,nparam)
        if(nparam<4)then
                print*,"Error"
                stop
        end if
        L=parametros(1)
        n=int(parametros(2))
        TOL=parametros(3)
        max_iter=int(parametros(4))

        allocate(V(n+1,n+1))
        V=0.0d0
        h=L/n

        !condicion frontera
        do i=0,n
         V(i+1,n+1)=100.0d0
        end do

        call resolver_laplace(V, n, L, TOL, max_iter, iter_final, convergencia)

        if(convergencia)then
                print*,"Convergencia alcanzada en ",iter_final,"iteraciones"
        else
                print*,"No convergio"
        end if

        open(unit=10,file="4_1.dat",status="replace")
        do j=n+1,1,-1
         do i=1,n+1
          write(10,*)(i-1)*h, (j-1)*h, V(i,j)
         end do
         write(10,*)
        end do
        close(10)

end program ejercicio4_1
